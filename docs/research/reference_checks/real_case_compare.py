"""Pumping and gate flows of the frozen-plasma copies of a real case made by real_case_inputs.py, side by side.
Usage: real_case_compare.py <iterations to leave out> <folder> <folder> ...   (matplotlib/3.10.9-gfbf-2026.1 SciPy-bundle/2026.05-gfbf-2026.1); changes are relative to the first folder
Surface 74, the half transparent plate, counts as a wall since 2026-12-26: D turns into D2 there too (8 % of all D2 made below; run10_balance.py)"""
import glob, os, sys
import numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__))); skip, cases = int(sys.argv[1]), sys.argv[2:]; sys.argv = sys.argv[:1]
exec(open("noise.py").read().split('K=["30"')[0])
walls = np.array([*range(39, 82), *range(89, 103)]) - 1; base = None
names = ("D2 hits on pump", "D hits on pump", "D2 hits below", "D hits below", "D2 made below", "D2 down gate 1", "D2 down gate 2", "D2 up gate 1", "D2 up gate 2", "T down gate 1", "T down gate 2", "pump hits / D2 made or coming down")
for c in cases:
    t = []
    for f in sorted(glob.glob(c + "/snap/fort.44.*"))[skip:]:
        e = {k.replace(" ", ""): np.asarray(v, float) for k, v in read_eirene_data_fields(f).items() if "wld" in k}
        m, a, r, ra, E = (e[q + "(0)"] for q in ("wldnm", "wldna", "wldrm", "wldra", "ewldm")); w = np.append(walls, 102)
        z = np.zeros(len(a)); z[102] = .05; made = ((1 - z[w]) * a[w] - ra[w]).sum() / 2
        t.append([m[102], a[102], m[w].sum(), a[w].sum(), made, m[103], m[104], -r[103], -r[104], E[103] / 2 * 11604.5, E[104] / 2 * 11604.5, m[102] / (made + m[103] + m[104])])
    t = np.array(t); m, s = t.mean(0), t.std(0, ddof=1) / len(t)**.5; base = (m, s) if base is None else base
    print(os.path.basename(c), len(t), "iterations")
    for n, x, d, x0, d0 in zip(names, m, s, *base): print("   %-36s %10.4g +- %.1f %%   %+6.2f +- %.2f %%" % (n, x, 100 * d / x, 100 * (x / x0 - 1), 100 * np.hypot(d / x, d0 / x0)))
