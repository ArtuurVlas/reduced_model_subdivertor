"""Steady BGK gas in a 2D polygon, solved along characteristics.

    v . grad f = nu (M[n, u, T] - f),      nu = rate * n        (rate [m^3/s], constant)

Walls and pump re-emit diffusely what they do not capture; gates let a Maxwellian in and re-emit
(1 - absorbance) of what reaches them. Same boundary conditions as the view factor model (radiosity/).

Method (long characteristics, as in neutron transport codes):
- parallel tracks in many directions through a triangle mesh; density, velocity and temperature are constant
  per triangle, so f is known in closed form along every track, for every speed;
- M is the full Maxwellian. Inside GMRES it is linearised in u and T - T0 (not in the density),
  n [1 + 2 c.u + (c^2 - 3/2) theta]; the outer loop corrects for the difference (full=False leaves it out);
- the speeds out of the plane are integrated out (distributions g and h);
- unknowns: n, n u, n theta per triangle and the re-emission per panel. For a fixed nu the problem is linear and
  solved with GMRES, one sweep over the tracks per iteration, no matrix stored; nu follows n in an outer loop.
Panel lengths and segment lengths are the ones the tracks see, so that particles are conserved exactly.

Scaled units inside: density n0, speed v0 = sqrt(2 k T0 / m), length m.
"""
import ctypes
import functools
import hashlib
import os
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres

from radiosity.constants import K_B, M_D2
from radiosity.gatesource import complete_absorbance
from radiosity.geometry import refuse_plates
from radiosity.mesh import build_mesh
from radiosity.solver import panel_zeta

RATE_EIRENE = 4.505e-16     # [m^3/s] EIRENE's D2-D2 BGK rate below 0.1 eV (exp(-20.945) T[eV]^0.25 1e-6 at 0.1 eV)
_SOURCE = Path(__file__).with_name("tracks.c")


def _library():
    """tracks.c compiled for this machine (once per version of the source and processor)."""
    cpu = next((x for x in open("/proc/cpuinfo") if x.startswith("model name")), "") if os.path.exists("/proc/cpuinfo") else ""
    key = hashlib.sha1(_SOURCE.read_bytes() + cpu.encode()).hexdigest()[:12]
    out = Path(tempfile.gettempdir()) / f"tracks_{os.getuid()}_{key}.so"
    if not out.exists():
        tmp = out.with_suffix(f".{os.getpid()}.so")
        subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-fopenmp", "-shared", "-fPIC", str(_SOURCE),
                        "-o", str(tmp), "-lm"], check=True)
        os.replace(tmp, out)
    lib = ctypes.CDLL(str(out))
    lib.lay_tracks.restype = ctypes.c_long
    lib.sweep.restype = None
    return lib


def _p(a):
    return a.ctypes.data_as(ctypes.c_void_p) if a is not None else None


@functools.lru_cache(maxsize=None)               # takes half a second
def speed_quadrature(S):
    """Gauss points c and weights q for int_0^inf c exp(-c^2) F(c) dc (discretised Stieltjes)."""
    x, w = np.polynomial.legendre.leggauss(2000)
    x, w = 5.0 * (x + 1), 5.0 * w
    w = w * x * np.exp(-x * x)
    a, b, p0, p1, n0 = np.zeros(S), np.zeros(S), np.zeros_like(x), np.ones_like(x), 1.0
    for k in range(S):
        n1 = np.sum(w * p1 * p1)
        a[k], b[k] = np.sum(w * x * p1 * p1) / n1, n1 / n0
        p0, p1, n0 = p1, (x - a[k]) * p1 - (b[k] if k else 0.0) * p0, n1
    lam, V = np.linalg.eigh(np.diag(a) + np.diag(np.sqrt(b[1:]), 1) + np.diag(np.sqrt(b[1:]), -1))
    q = b[0] * V[0] ** 2
    lam.flags.writeable = q.flags.writeable = False     # shared between callers
    return lam, q


class Tracks:
    """Tracks through a triangle mesh: D line directions over half a turn (each used both ways), spacing d [m]."""

    def __init__(self, nodes, triangles, panels, D=48, d=0.001):
        self.lib, self.D, self.d = _library(), D, d
        xy, tri = np.ascontiguousarray(nodes, float), np.array(triangles, np.int32)
        a, b, c = xy[tri[:, 0]], xy[tri[:, 1]], xy[tri[:, 2]]
        area = 0.5 * ((b - a)[:, 0] * (c - a)[:, 1] - (b - a)[:, 1] * (c - a)[:, 0])
        flip = area < 0
        tri[flip] = tri[flip][:, [0, 2, 1]]
        self.nodes, self.tri, self.area = xy, tri, np.abs(area)
        K, B = len(tri), len(panels["p0"])
        # neighbours; boundary edges get the number of their panel
        key = lambda p: (round(p[0], 9), round(p[1], 9))
        panel = {(key(p), key(q)): i for i, (p, q) in enumerate(zip(panels["p0"], panels["p1"]))}
        edge = {(int(t[i]), int(t[(i + 1) % 3])): (k, i) for k, t in enumerate(tri) for i in range(3)}
        nb = np.empty((K, 3), np.int32)
        et, el = np.full(B, -1, np.int32), np.full(B, -1, np.int32)
        for (u, v), (k, i) in edge.items():
            o = edge.get((v, u))
            if o:
                nb[k, i] = o[0]
            else:
                q = panel[key(xy[u]), key(xy[v])]
                nb[k, i], et[q], el[q] = -1 - q, k, i
        if (et < 0).any():
            raise ValueError("panels that are not an edge of the mesh")
        self.K, self.B = K, B
        self.phi = (np.arange(D) + 0.5) * np.pi / D
        self.cs, self.sn = np.cos(self.phi), np.sin(self.phi)
        size = np.ptp(xy, axis=0).sum()
        max_tr = int(8 * size / d + 1000)
        max_seg = int(3 * self.area.sum() / d / np.sqrt(self.area.mean()) + 20 * max_tr)
        parts, self.dir_tr = [], np.zeros(D + 1, np.int64)
        nseg = ctypes.c_long()
        for k in range(D):
            i, o = np.empty(max_tr, np.int32), np.empty(max_tr, np.int32)
            s, sc, sl = np.empty(max_tr + 1, np.int64), np.empty(max_seg, np.int32), np.empty(max_seg)
            n = self.lib.lay_tracks(ctypes.c_long(B), _p(xy), _p(tri), _p(nb), _p(et), _p(el), ctypes.c_double(self.cs[k]),
                                    ctypes.c_double(self.sn[k]), ctypes.c_double(d), ctypes.c_long(max_tr - 1),
                                    ctypes.c_long(max_seg), _p(i), _p(o), _p(s), _p(sc), _p(sl), ctypes.byref(nseg),
                                    ctypes.c_long(10 * K))
            if n < 0:
                raise RuntimeError(f"lay_tracks failed ({n}) for direction {k}")
            m = nseg.value
            sc, sl = sc[:m].copy(), sl[:m]
            # every direction sees the exact area of every triangle
            seen = np.bincount(sc, sl, K) * d
            missed = seen <= 0
            if missed.any():
                raise ValueError(f"direction {k}: {missed.sum()} triangles without a track; take a smaller spacing d")
            sl = (sl * (self.area / seen)[sc]).astype(np.float32)
            parts.append((i[:n].copy(), o[:n].copy(), s[:n].copy(), sc, sl))
            self.dir_tr[k + 1] = self.dir_tr[k] + n
        off = np.cumsum([0] + [len(p[3]) for p in parts])
        self.tr_in = np.concatenate([p[0] for p in parts])
        self.tr_out = np.concatenate([p[1] for p in parts])
        self.tr_start = np.concatenate([p[2] + off[k] for k, p in enumerate(parts)] + [off[-1:]]).astype(np.int64)
        self.seg_cell = np.concatenate([p[3] for p in parts])
        self.seg_len = np.concatenate([p[4] for p in parts])
        dphi = np.pi / D
        self.wtr = np.full(D, d * dphi / np.pi)
        # length of each panel as the tracks see it (used for all rates)
        self.length = 0.5 * d * dphi * (np.bincount(self.tr_in, minlength=B) + np.bincount(self.tr_out, minlength=B))

    def sweep(self, src, em, emT, tau, c, q, gin=None, full=False):
        """New moments per cell (K, 4), arriving particle and energy flux per panel (scaled units);
        self.arrM: arriving in-plane momentum flux (B, 2)."""
        mom, arr, arrE, arrM = np.empty((self.K, 4)), np.empty(self.B), np.empty(self.B), np.empty((self.B, 2))
        L = ctypes.c_long
        self.lib.sweep(L(self.K), L(self.B), L(self.D), L(len(c)), _p(self.dir_tr), _p(self.cs), _p(self.sn), _p(self.wtr),
                       _p(self.tr_in), _p(self.tr_out), _p(self.tr_start), _p(self.seg_cell), _p(tau), _p(self.seg_len),
                       _p(c), _p(q), _p(src), _p(em), _p(emT), _p(gin), L(int(full)), _p(mom), _p(arr), _p(arrE), _p(arrM))
        self.arrM = arrM / self.length[:, None]
        return mom / self.area[:, None], arr / self.length, arrE / self.length


def solve(geometry, mesh_size, gates, *, rate=RATE_EIRENE, zeta_pump=0.3, absorbance=None, T_wall=300.0, D=48, d=None,
          S=12, tol=1e-6, outer=30, tracks=None, start=None, full=True, verbose=False):
    """Solve the case; gates: label -> {"n": [m^-3], "T": [K]} (gas at rest outside the gate).

    rate [m^3/s]: collision rate per particle and density (0: free-molecular). D line directions over half a turn,
    d track spacing [m] (default mesh_size / 8), S speeds. tol: relative change of the density between outer steps.
    start: earlier result on the same mesh. Returns a dict: n [m^-3], u (K, 2) [m/s], T [K] per triangle, Phi
    [m^-2 s^-1] per panel, fractions, balance, iteration counts, times.
    """
    t0 = time.perf_counter()
    if tracks is None:
        refuse_plates(geometry, "moc.py")
        panels, nodes, triangles, _ = build_mesh(geometry, mesh_size)
        tracks = Tracks(nodes, triangles, panels, D, mesh_size / 8 if d is None else d)
        tracks.panels = panels
    tr, panels = tracks, tracks.panels
    t1 = time.perf_counter()
    K, B, label = tr.K, tr.B, panels["label"]
    T0, n0 = 300.0, max(g["n"] for g in gates.values())
    v0 = np.sqrt(2 * K_B * T0 / M_D2)
    c, q = speed_quadrature(S)
    zeta = panel_zeta(panels, zeta_pump, complete_absorbance(panels, absorbance, zeta_pump))
    emT, n_in = np.full(B, T_wall / T0), np.zeros(B)
    for g, v in gates.items():
        emT[label == g], n_in[label == g] = v["T"] / T0, v["n"] / n0
    b = 1 / emT
    unit = 2 / np.pi * (q * c * b[:, None] * np.exp((1 - b)[:, None] * c**2)).sum(1)      # flux of a density 1
    refl = (1 - zeta) / unit
    sweeps = [0]

    def once(x, n_in, tau, full=False):
        """x = (moments, re-emitted density) -> the same after one flight."""
        sweeps[0] += 1
        mom, arr, _ = tr.sweep(x[:4 * K].reshape(K, 4).copy(), x[4 * K:] + n_in, emT, tau, c, q, full=full)
        return np.concatenate([mom.ravel(), refl * arr]), arr

    x = np.concatenate([np.tile([n_in.max(), 0, 0, 0], K), np.zeros(B)]) if start is None else start["x"].copy()
    zero, history, its = np.zeros(B), [], []
    for it in range(outer):
        n_old = x[:4 * K:4].copy()
        tau = (rate * n0 / v0 * np.maximum(n_old, 0)[tr.seg_cell] * tr.seg_len).astype(np.float32)
        y, _ = once(x, n_in, tau, full and rate > 0)                                   # residual of the current state
        r = y - x
        change0 = np.abs(r).max()
        op = LinearOperator((len(x),) * 2, matvec=lambda z: z - once(z, zero, tau)[0], dtype=float)
        count = [0]
        atol = 0.1 * tol * np.linalg.norm(x)
        dx, info = gmres(op, r, rtol=1e-2 if rate > 0 else 0, atol=atol, restart=60, maxiter=10,
                         callback=lambda _: count.__setitem__(0, count[0] + 1), callback_type="pr_norm")
        x = x + dx
        n = x[:4 * K:4]
        change = np.sqrt(np.average((n - n_old)**2, weights=tr.area)) / np.average(n, weights=tr.area)
        history.append(change); its.append(count[0])
        if verbose:
            print(f"  outer {it + 1}: GMRES {count[0]}, density change {change:.1e}, residual before {change0:.1e}")
        if change < tol:
            break
    tau = (rate * n0 / v0 * np.maximum(x[:4 * K:4], 0)[tr.seg_cell] * tr.seg_len).astype(np.float32)
    y, arr = once(x, n_in, tau, full and rate > 0)
    t2 = time.perf_counter()
    mom = y[:4 * K].reshape(K, 4)
    n = mom[:, 0]
    u = mom[:, 1:3] / n[:, None]
    # n theta holds the total energy: take the flow energy (m u^2 / 2) out
    T = T0 * (1 + mom[:, 3] / n - 2 / 3 * (u**2).sum(1))
    inflow = (unit * n_in * tr.length).sum()
    out = zeta * arr * tr.length / inflow
    frac = {"pumped": out[label == "pump"].sum(), **{g: out[label == g].sum() for g in gates}}
    return {"n": n * n0, "u": u * v0, "T": T, "Phi": arr * n0 * v0, "fractions": frac, "balance": sum(frac.values()),
            "tracks": tr, "panels": panels, "x": x, "sweeps": sweeps[0], "outer": len(history), "gmres": its,
            "history": history, "time_tracks": t1 - t0, "time_solve": t2 - t1, "segments": len(tr.seg_cell)}
