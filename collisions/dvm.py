"""Second approach: discrete velocities on the triangle mesh, linear discontinuous Galerkin in space, upwind sweeps.

Same BGK equation, boundary conditions, speeds, scaled units, GMRES and outer loop as collisions/moc.py; only the transport differs:
instead of following tracks, every direction and speed is swept cell by cell, with a linear profile per triangle that may jump
between triangles. Particles are conserved per cell. The collision rate is constant per triangle.
"""
import ctypes
import hashlib
import os
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres

from collisions.moc import RATE_EIRENE, speed_quadrature
from radiosity.constants import K_B, M_D2
from radiosity.gatesource import complete_absorbance
from radiosity.mesh import build_mesh
from radiosity.solver import panel_zeta

_SOURCE = Path(__file__).with_name("dgsweep.c")


def _library():
    cpu = next((x for x in open("/proc/cpuinfo") if x.startswith("model name")), "") if os.path.exists("/proc/cpuinfo") else ""
    out = Path(tempfile.gettempdir()) / f"dgsweep_{os.getuid()}_{hashlib.sha1(_SOURCE.read_bytes() + cpu.encode()).hexdigest()[:12]}.so"
    if not out.exists():
        tmp = out.with_suffix(f".{os.getpid()}.so")
        subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-fopenmp", "-shared", "-fPIC", str(_SOURCE), "-o", str(tmp), "-lm"], check=True)
        os.replace(tmp, out)
    return ctypes.CDLL(str(out))


_p = lambda a: a.ctypes.data_as(ctypes.c_void_p)
_L = ctypes.c_long


class Mesh:
    """Triangles, neighbours and sweep orders for 2 D directions over the full turn."""

    def __init__(self, nodes, triangles, panels, D):
        self.lib, self.panels = _library(), panels
        xy, tri = np.ascontiguousarray(nodes, float), np.array(triangles, np.int32)
        a, b, c = xy[tri[:, 0]], xy[tri[:, 1]], xy[tri[:, 2]]
        area = 0.5 * ((b - a)[:, 0] * (c - a)[:, 1] - (b - a)[:, 1] * (c - a)[:, 0])
        tri[area < 0] = tri[area < 0][:, [0, 2, 1]]
        self.xy, self.tri, self.area, self.K, self.B = xy, tri, np.abs(area), len(tri), len(panels["p0"])
        key = lambda p: (round(p[0], 9), round(p[1], 9))
        panel = {(key(p), key(q)): i for i, (p, q) in enumerate(zip(panels["p0"], panels["p1"]))}
        edge = {(int(t[i]), int(t[(i + 1) % 3])): k for k, t in enumerate(tri) for i in range(3)}
        self.nb = np.array([[edge[v, u] if (v, u) in edge else -1 - panel[key(xy[u]), key(xy[v])]
                             for u, v in ((int(t[i]), int(t[(i + 1) % 3])) for i in range(3))] for t in tri], np.int32)
        phi = (np.arange(2 * D) + 0.5) * np.pi / D
        self.ND, self.ex, self.ey, self.w = 2 * D, np.cos(phi), np.sin(phi), 1 / D
        self.order = np.empty((2 * D, self.K), np.int32)
        if self.lib.order(_L(self.K), _L(2 * D), _p(xy), _p(tri), _p(self.nb), _p(self.ex), _p(self.ey), _p(self.order)):
            raise RuntimeError("no sweep order for a direction")

    def sweep(self, src, em, sig, c, q, full=False):
        mom, arr, arrE = np.empty((self.K, 3, 4)), np.empty(self.B), np.empty(self.B)
        src, em = np.ascontiguousarray(src, float), np.ascontiguousarray(em, float)
        self.lib.dg_sweep(_L(self.K), _L(self.B), _L(self.ND), _L(len(c)), _p(self.xy), _p(self.tri), _p(self.nb), _p(self.order),
                          _p(self.ex), _p(self.ey), ctypes.c_double(self.w), _p(c), _p(q), _p(sig), _p(src), _p(em), _L(int(full)),
                          _p(mom), _p(arr), _p(arrE))
        return mom, arr, arrE


def solve(geometry, mesh_size, gates, *, rate=RATE_EIRENE, zeta_pump=0.3, absorbance=None, D=48, S=12, tol=1e-5, outer=30,
          mesh=None, start=None):
    """As collisions.moc.solve, for walls and gate gas at 300 K. Fields are averages per triangle."""
    t0 = time.perf_counter()
    if mesh is None:
        panels, nodes, triangles, _ = build_mesh(geometry, mesh_size)
        mesh = Mesh(nodes, triangles, panels, D)
    if any(g["T"] != 300.0 for g in gates.values()):
        raise ValueError("gate gas must be at 300 K")
    P, K, B, label = mesh.panels, mesh.K, mesh.B, mesh.panels["label"]
    t1 = time.perf_counter()
    n0, v0 = max(g["n"] for g in gates.values()), np.sqrt(2 * K_B * 300.0 / M_D2)
    c, q = speed_quadrature(S)
    zeta = panel_zeta(P, zeta_pump, complete_absorbance(P, absorbance, zeta_pump))
    n_in = np.zeros(B)
    for g, v in gates.items():
        n_in[label == g] = v["n"] / n0
    # emitted flux of density 1 with these directions, per panel: exact conservation
    N = np.stack([P["p1"][:, 1] - P["p0"][:, 1], P["p0"][:, 0] - P["p1"][:, 0]], 1)
    into = -(N @ np.stack([mesh.ex, mesh.ey]))
    unit = mesh.w * np.clip(into, 0, None).sum(1) * (q * c).sum()
    refl, M = (1 - zeta) / unit, 12 * K
    sweeps = [0]

    def once(x, extra, sig, full):
        sweeps[0] += 1
        mom, arr, _ = mesh.sweep(x[:M].reshape(K, 3, 4), x[M:] + extra, sig, c, q, full)
        return np.concatenate([mom.ravel(), refl * arr]), arr

    x = np.concatenate([np.tile([n_in.max(), 0, 0, 0], 3 * K), np.zeros(B)]) if start is None else start["x"].copy()
    its, zero = [], np.zeros(B)
    mean = lambda x: x[:M].reshape(K, 3, 4).mean(1)
    for _ in range(outer):
        old = mean(x)[:, 0]
        sig = rate * n0 / v0 * np.maximum(old, 0)
        r = once(x, n_in, sig, rate > 0)[0] - x
        count = [0]
        dx, _info = gmres(LinearOperator((len(x),) * 2, matvec=lambda z: z - once(z, zero, sig, False)[0], dtype=float), r,
                          rtol=1e-2 if rate > 0 else 0, atol=0.1 * tol * np.linalg.norm(x), restart=60, maxiter=10,
                          callback=lambda _: count.__setitem__(0, count[0] + 1), callback_type="pr_norm")
        x = x + dx
        its.append(count[0])
        if np.sqrt(np.average((mean(x)[:, 0] - old)**2, weights=mesh.area)) / np.average(mean(x)[:, 0], weights=mesh.area) < tol:
            break
    y, arr = once(x, n_in, rate * n0 / v0 * np.maximum(mean(x)[:, 0], 0), rate > 0)
    m = mean(y)
    u = m[:, 1:3] / m[:, :1]
    out = zeta * arr / (unit * n_in).sum()
    frac = {"pumped": out[label == "pump"].sum(), **{g: out[label == g].sum() for g in gates}}
    return {"n": m[:, 0] * n0, "u": u * v0, "T": 300 * (1 + m[:, 3] / m[:, 0] - 2 / 3 * (u**2).sum(1)), "fractions": frac,
            "balance": sum(frac.values()), "mesh": mesh, "x": x, "sweeps": sweeps[0], "gmres": its,
            "time_mesh": t1 - t0, "time_solve": time.perf_counter() - t1}
