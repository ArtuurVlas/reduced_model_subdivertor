"""Cell by cell: BGK background used by an iteration against the field it produced, from copies of fort.13 taken while EIRENE ran.
Use: python3 bgk_background_snapshots.py <case folder> <copy of fort.13> ...   (each copy = field produced by one iteration = background of the next)
After a run only the last fort.13 is left, and it equals fort.46 of the same iteration, so then this comparison is not possible."""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from bgk_background_convergence import read
B = "/data/leuven/380/vsc38070/solps-iter/"; sys.path.insert(0, B)
from scripts.PythonPostProcessing.IO import read_triangle_mesh_us
from scripts.PythonPostProcessing.Calc import TriangleGrid
d = sys.argv[1].rstrip("/") + "/"; its = read(d); m = read_triangle_mesh_us(d + "fort.33", d + "fort.34", d + "fort.35")
cv = TriangleGrid(m.nodes, m.cells, m.plasma_cell).cv
x = m.nodes[m.cells]; a, b = x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]; V = .5 * abs(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]) * x.mean(1)[:, 0]
S = {}
for f in sys.argv[2:]:
    raw = open(f, "rb").read()
    if len(raw) != 3377608: continue
    q = np.frombuffer(raw[4:-4], "<f8").reshape(5, -1, 4)[:, :len(V), 3]      # T [eV], n [cm-3], vR, vZ, vphi [cm/s] of D2(B)
    hit = [k for k, i in enumerate(its) if all(abs(q[1, cv == j - 1][0] / c - 1) < 6e-5 for j, c in i["cell"].items() if c > 0)]
    if len(hit) == 1:
        if hit[0] + 1 in S and abs(S[hit[0] + 1] - q).max() > 0: print('two different copies of iteration', hit[0] + 1)
        S[hit[0] + 1] = q
    else: print('no iteration found for', f, hit)
ks = sorted(S); ok = np.all([S[k][1] > 1e3 for k in ks], 0); V = V[ok]; print(d.split("/")[-2], "iterations found:", ks, "cells", ok.sum())
Q = np.array([[S[k][1][ok], S[k][2][ok] / 100, S[k][3][ok] / 100, S[k][0][ok] * 11604.518] for k in ks]); w = Q[:, 0].mean(0) * V
pairs = [(i, i + 1) for i in range(len(ks) - 1) if ks[i + 1] == ks[i] + 1]
r = [np.sum(V * abs(Q[i, 0] - Q[j, 0])) / np.sum(V * Q[j, 0]) / (its[ks[j] - 1]["dn"] / its[ks[j] - 1]["n"]) for i, j in pairs]
print("density: |previous output - this output| / RESDEN printed by EIRENE: %.4f to %.4f (%d pairs)" % (min(r), max(r), len(r)))
t = np.array(ks) - np.mean(ks); M = len(ks)
for name, v, unit in (("n", Q[:, 0] / Q[:, 0].mean(0), "rel."), ("vR", Q[:, 1], "m/s"), ("vZ", Q[:, 2], "m/s"), ("T", Q[:, 3], "K")):
    sd = v.std(0, ddof=1); rho = np.mean([(v[i] - v.mean(0)) * (v[j] - v.mean(0)) for i, j in pairs], 0).sum() / v.var(0).sum()
    rms = lambda e: np.sqrt(np.average(e ** 2, weights=w))
    used = np.array([rms(v[j] - v[i]) for i, j in pairs]); fitted = np.polyfit(t, v, 1); res = np.sqrt(((v - fitted[1] - t[:, None] * fitted[0]) ** 2).sum(0) / (M - 2))
    z = fitted[0] * np.sqrt((t ** 2).sum()) / res; drift = rms(fitted[0]) * (t[-1] - t[0]); noise = rms(res) / np.sqrt((t ** 2).sum()) * (t[-1] - t[0])
    print("  %-3s [%s] noise per cell and iteration %.3g | used - produced: rms %.3g (first 3 %.3g, last 3 %.3g), noise only gives %.3g | rho %.2f | drift %d to %d: rms %.3g, noise only %.3g, z^2 %.2f (1 expected)"
          % (name, unit, rms(sd), used.mean(), used[:3].mean(), used[-3:].mean(), 2 ** .5 * rms(sd), rho, ks[0], ks[-1], drift, noise, np.average(z ** 2, weights=w)))
