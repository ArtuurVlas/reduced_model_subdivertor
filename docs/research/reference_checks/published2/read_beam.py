"""Solid hot bar ("beam") in a cold box (Su et al., arXiv 1901.01865, figures Beam_P_Q.pdf and Beam_F_H.pdf) -> beam.npz. Read from the drawing instructions (pdf_paths.py), axes from the tick marks.
surface_{P,Q}_{013,130,1296}_{boltzmann,dsmc}: (distance along the bar from its upper left corner, down, right, up, left; value). DSMC: Zhu & Guo 2017, another group and method.
force_x, force_y, heat _{081,05,10}: (Kn, value).  Usage: python3 read_beam.py <folder with su_Beam_P_Q.json and su_Beam_F_H.json>"""
import json
import sys
from pathlib import Path

import numpy as np

folder, out = Path(sys.argv[1]), {}
load = lambda f: [(c, da, np.array([p for q in s for p in q])) for _, _, c, s, da in json.loads((folder / f).read_text())["paths"]]
mid = lambda p: (p.min(0) + p.max(0)) / 2

p = load("su_Beam_P_Q.json")
for q, first, symbols, x0, x1, y, v in (("P", 18, (30, 183), 71.0, 476.82, (46.52, 379.16), (.86, .90)), ("Q", 207, (219, 313), 557.98, 963.80, (46.52, 366.37), (0, .25))):
    conv = lambda a: np.column_stack([(a[:, 0] - x0) / (x1 - x0) * 12, v[0] + (a[:, 1] - y[0]) / (y[1] - y[0]) * (v[1] - v[0])])
    for i, kn in enumerate(("013", "130", "1296")):
        out[f"surface_{q}_{kn}_boltzmann"] = np.concatenate([conv(p[first + 4 * i + j][2]) for j in range(4)])
    kinds = {5: [], 0: [], 4: []}                                      # squares, circles, triangles: Kn 0.13, 1.30, 12.96, drawn in this order
    marks = [conv(mid(a)[None])[0] for _, _, a in p[symbols[0]:symbols[1]]]
    cut = [0, 79, 122, 153] if q == "P" else [0, 55, 80, 94]
    for i, kn in enumerate(("013", "130", "1296")):
        a = np.array(marks[cut[i]:cut[i + 1]])
        out[f"surface_{q}_{kn}_dsmc"] = a[(a[:, 0] < 12.01) & (a[:, 1] > v[0])]                      # those beyond the axis are not visible in the figure
p = load("su_Beam_F_H.json")
curves = [(da, a) for _, da, a in p if len(a) == 8]
y_all = [a.min(0) for _, _, a in p if len(a) == 2 and abs(np.ptp(a[:, 0]) - 3.5) < .01 and np.ptp(a[:, 1]) == 0]
for k, name in enumerate(("force_x", "force_y", "heat")):
    left = (80.5, 631.94, 1183.37)[k]
    t = sorted(a[1] for a in y_all if abs(a[0] - left) < .1)
    lo, hi = ((-.030, -.005), (-.030, -.005), (1.0, 3.0))[k]
    a10 = [a[0, 0] for _, _, a in p if len(a) == 2 and np.ptp(a[:, 0]) == 0 and abs(np.ptp(a[:, 1]) - 3.5) < .01 and left < a[0, 0] < left + 470]
    a10 = sorted(set(np.round(a10, 2)))
    decade = np.median(np.diff(a10))
    one = a10[1] if k < 2 else a10[0]
    for da, a in curves[3 * k:3 * k + 3]:
        om = "10" if da and da != "0" and len(da) == 4 else "05" if da and da != "0" and len(da) == 2 else "081"
        out[f"{name}_{om}"] = np.column_stack([10**((a[:, 0] - one) / decade), lo + (a[:, 1] - t[0]) / (t[-1] - t[0]) * (hi - lo)])
np.savez_compressed(Path(__file__).parent / "beam.npz", **out)
for k, a in out.items():
    print(k, len(a), a[0].round(4), a[-1].round(4) if len(a) != 8 else a.round(4).tolist())
