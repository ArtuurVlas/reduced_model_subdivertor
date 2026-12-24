"""DG solver with the background (rate, flow, temperature) averaged over EIRENE's triangles; molecules still restart where they collided.
Any temperature, unlike cells_eirene.py (linearised around 300 K). First cells_extract.py. Usage: cells_nonlinear.py <case> [mesh size]"""
import sys, time
from pathlib import Path
import numpy as np
W = str(Path(__file__).resolve().parents[3]); sys.path.insert(0, W)
from radiosity.geometry import load_geometry
from radiosity.mesh import build_mesh
from collisions import dvm
# EIRENE: fractions and errors from 2026-12-24-bgk-background-convergence.md
EIRENE = {"2.5": (.3769, .33395, .28919), "1": (.3957, .32322, .28113), "0.5": (.41366, .31394, .27240), "hotwall": (.34393, .35496, .30110), "hotgas": (.4904, .2721, .2375)}
case, size = sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else .01
A = {"gate1": .5, "gate2": .5}; Tw = 812. if case == "hotwall" else 300.
if case == "hotgas":
    g = {"gate1": {"n": 3.6e19, "T": 1500., "V": (-500., -500., 0.)}, "gate2": {"n": 3.6e19, "T": 1000., "V": (300., -500., 0.)}}
else:
    g = {k: {"n": 9e19 / float(case) if case[0] != "h" else 3.6e19, "T": 300.} for k in A}
E = np.load("/tmp/claude-2538070/eirene.npz"); tri = E["tri"]; a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
cr = lambda u, v: u[..., 0] * v[..., 1] - u[..., 1] * v[..., 0]


T0 = Tw          # reference temperature of the solver: all surfaces are equally warm here


class Cells(dvm.Mesh):
    def __init__(self, *args):
        super().__init__(*args)
        self.cell = np.empty(self.K, int)
        for i, p in enumerate(self.xy[self.tri].mean(1)):
            q = np.stack([cr(b - a, p - a), cr(c - b, p - b), cr(a - c, p - c)]); q = np.where(q.sum(0) > 0, q, -q); self.cell[i] = np.argmax(q.min(0) / q.sum(0))
        self.volume = np.bincount(self.cell, self.area, len(tri)); self.on = self.warm = self.cut = False
        self.share = np.minimum(E["share"], 1)[self.cell]

    def average(self, m):
        return np.stack([np.bincount(self.cell, self.area * x, len(tri)) / np.maximum(self.volume, 1e-30) for x in m.T], 1)[self.cell]

    def sweep(self, src, em, shape, sig, *args, **kw):
        if self.on:
            m = src.mean(1); M = self.average(m); sig = sig * M[:, 0] / m[:, 0]
            if self.cut:        # EIRENE divides by the whole cell, also where a gate cuts it and only a part has gas (found by the reviewer)
                sig = sig * self.share
            if self.warm:       # EIRENE's rate: constant below 1160 K, then T^0.25
                T = T0 * (1 + M[:, 3] / M[:, 0] - 2 / 3 * ((M[:, 1:3] / M[:, :1])**2).sum(1)); self.T = T
                sig = sig * np.maximum(T / 1160, 1)**.25
            src = src[:, :, :1] * (M / M[:, :1])[:, None, :]        # local density, flow and energy per molecule of the cell
        return super().sweep(src, em, shape, sig, *args, **kw)


geo = load_geometry(W + "/geometries/jt60sa_subdivertor.toml"); panels, nodes, triangles, _ = build_mesh(geo, size); mesh = Cells(nodes, triangles, panels, 48)
run = lambda rate, start=None: dvm.solve(geo, size, g, rate=rate, absorbance=A, D=48, S=16, mesh=mesh, accelerate=rate > 0, T_wall=Tw, T_reflect={k: Tw for k in A}, tol=1e-5, start=start)
f = lambda s: np.array([float(x) for x in s["fractions"].values()])
t = time.time(); s0 = run(0); s = run(dvm.RATE_EIRENE); mesh.on = True; e = run(dvm.RATE_EIRENE, s); R = np.array(EIRENE[case])
mesh.cut = True; k = run(dvm.RATE_EIRENE, e); mesh.warm = True; h = run(dvm.RATE_EIRENE, k)
print(f"{case:8s} mesh {size*1e3:g} mm, {len(np.unique(mesh.cell))} EIRENE cells | no collisions {f(s0)[0]:.5f} | solver {f(s).round(5)} | in EIRENE's cells {f(e).round(5)} | EIRENE {R}")
print(f"         solver - EIRENE {(1e5*(f(s)-R)).round()}  in cells - EIRENE {(1e5*(f(e)-R)).round()} x1e-5 [{time.time()-t:.0f} s]", flush=True)
print(f"         and cells cut by the gates {f(k).round(5)}  - EIRENE {(1e5*(f(k)-R)).round()} x1e-5")
print(f"         and the higher rate above 1160 K: pumped {f(h)[0]:.5f}, hottest cell {mesh.T.max():.0f} K", flush=True)
