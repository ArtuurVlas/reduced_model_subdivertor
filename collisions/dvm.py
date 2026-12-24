"""Second approach: discrete velocities on the triangle mesh, linear discontinuous Galerkin in space, upwind sweeps.

Same BGK equation, boundary conditions, speeds and scaled units as collisions/moc.py. The transport differs:
instead of following tracks, every direction and speed is swept cell by cell, with a linear profile per triangle that may jump
between triangles. Particles are conserved per cell. The collision rate is constant per triangle.
Solver: Newton with GMRES. At low Kn, start from a solution at higher Kn (start=).
"""
import ctypes
import hashlib
import os
import subprocess
import tempfile
import time
import warnings
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres

from collisions.moc import RATE_EIRENE, speed_quadrature
from collisions.synthetic import Accelerator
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


def solve(geometry, mesh_size, gates, *, rate=RATE_EIRENE, zeta_pump=0.3, absorbance=None, D=48, S=12, tol=1e-6, outer=30,
          mesh=None, start=None, accelerate=False):
    """As collisions.moc.solve, for walls and gate gas at 300 K. Fields are averages per triangle.
    tol: relative error of the moments (without accelerate: their change in one flight). accelerate: fluid preconditioner (collisions/synthetic.py), for low Kn."""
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
    nu = lambda x: rate * n0 / v0 * np.maximum(mean(x)[:, 0], 0)

    def physical(x):
        m = x[:M].reshape(-1, 4)
        return (m[:, 0] > 0).all() and (1 + m[:, 3] / m[:, 0] - 2 / 3 * ((m[:, 1:3] / m[:, :1])**2).sum(1) > 0).all()

    # Jacobian-free Newton-Krylov: GMRES on finite differences of the full residual, rate and Maxwellian included
    residual = lambda x: once(x, n_in, nu(x), rate > 0)[0] - x
    fluid = Accelerator(mesh, zeta) if accelerate else None

    def error(x, r):
        """Error of x relative to x. In dense gas the residual (the change in one flight) is far smaller than the error, so with
        the accelerator its estimate of the error is used."""
        if fluid:
            fluid.update(nu(x), mean(x)[:, 0])
        return np.linalg.norm(fluid(r) if fluid else r) / np.linalg.norm(x)

    r = residual(x)
    history = [error(x, r)]
    while len(its) < outer and history[-1] > tol:
        count, size = [0], np.linalg.norm(x)

        def jacobian(z):
            if rate == 0:
                return z - once(z, zero, np.zeros(K), False)[0]
            e = 1e-6 * size / max(np.linalg.norm(z), 1e-300)
            return (r - residual(x + e * z)) / e

        # right preconditioning: GMRES keeps watching the true residual; solve no further than Newton can use, nor than the tolerance asks
        dx, _info = gmres(LinearOperator((len(x),) * 2, matvec=(lambda z: jacobian(fluid(z))) if fluid else jacobian, dtype=float), r, rtol=1e-2,
                          atol=0.3 * tol / history[-1] * np.linalg.norm(r),
                          restart=100, maxiter=2, callback=lambda _: count.__setitem__(0, count[0] + 1), callback_type="pr_norm")
        if fluid:
            dx = fluid(dx)
        its.append(count[0])
        step = 1.0
        while step > 1e-3:
            y = x + step * dx
            if physical(y):
                r_new = residual(y)
                if np.linalg.norm(r_new) < (1 - 1e-4 * step) * np.linalg.norm(r):
                    break
            step /= 2
        else:
            if start is not None:
                raise RuntimeError(f"Newton step fails at residual {history[-1]:.1e}; start from a solution at higher Kn")
            # cold start too far off: first a rough solution at a quarter of the density
            thin = solve(geometry, mesh_size, {g: {**v, "n": v["n"] / 4} for g, v in gates.items()}, rate=rate, zeta_pump=zeta_pump,
                         absorbance=absorbance, D=D, S=S, tol=1e-3, outer=outer, mesh=mesh, accelerate=accelerate)
            s = solve(geometry, mesh_size, gates, rate=rate, zeta_pump=zeta_pump, absorbance=absorbance, D=D, S=S, tol=tol,
                      outer=outer, mesh=mesh, start=thin, accelerate=accelerate)
            return {**s, "sweeps": s["sweeps"] + thin["sweeps"] + sweeps[0], "time_mesh": t1 - t0, "time_solve": time.perf_counter() - t1}
        x, r = y, r_new
        history.append(error(x, r))
    y, arr = once(x, n_in, rate * n0 / v0 * np.maximum(mean(x)[:, 0], 0), rate > 0)
    m = mean(y)
    u = m[:, 1:3] / m[:, :1]
    out = zeta * arr / (unit * n_in).sum()
    frac = {"pumped": out[label == "pump"].sum(), **{g: out[label == g].sum() for g in gates}}
    if abs(sum(frac.values()) - 1) > 1e-3 or history[-1] > tol:
        warnings.warn(f"not converged: fractions add up to {sum(frac.values()):.4f}, error {history[-1]:.1e}; "
                      + ("take a smaller tol" if accelerate else "use accelerate=True"))
    return {"n": m[:, 0] * n0, "u": u * v0, "T": 300 * (1 + m[:, 3] / m[:, 0] - 2 / 3 * (u**2).sum(1)), "fractions": frac,
            "balance": sum(frac.values()), "mesh": mesh, "x": x, "sweeps": sweeps[0], "gmres": its, "history": history,
            "time_mesh": t1 - t0, "time_solve": time.perf_counter() - t1}
