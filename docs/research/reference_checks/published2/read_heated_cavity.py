"""Bottom-heated square cavity (Rana, Mohammadzadeh & Struchtrup 2015, Fig. 9 and 10): DSMC symbols of the normal heat flux -> heated_cavity.npz, keys {bottom,centre}_{005,013,030}: (x or y, q). Read from the drawing instructions, axes from the grid lines.
Usage: python3 read_heated_cavity.py <json of page 10 of the paper, made with pdf_paths.py>  (pages[9])"""
import json
import sys
from pathlib import Path

import numpy as np

p = [(np.array([v for q in s for v in q]), c) for _, _, c, s, _ in json.loads(Path(sys.argv[1]).read_text())["paths"]]
GRID = {  # x of 0.2 and 0.8; y of two grid lines and their values
    "bottom_005": ((133.2, 199.31), (577.81, 672.93), (.4, .8)), "bottom_013": ((275.84, 341.96), (583.8, 655.35), (.6, .9)), "bottom_030": ((418.6, 484.72), (582.03, 677.08), (.7, 1.2)),
    "centre_005": ((132.8, 198.31), (410.57, 483.07), (.1, .4)), "centre_013": ((276.84, 342.34), (400.8, 488.19), (.1, .7)), "centre_030": ((419.45, 484.96), (407.2, 491.12), (.2, 1.0))}
out = {k: {} for k in GRID}
for a, _ in p:
    if len(a) == 5 and (abs(np.ptp(a, 0) - 3.75) < .1).all():
        m = (a.min(0) + a.max(0)) / 2
        for k, (x, y, v) in GRID.items():
            if x[0] - 23 < m[0] < x[1] + 23 and (m[1] > 540) == k.startswith("bottom"):
                out[k][tuple(m.round(2))] = (.2 + .6 * (m[0] - x[0]) / (x[1] - x[0]), v[0] + (v[1] - v[0]) * (m[1] - y[0]) / (y[1] - y[0]))
out = {k: np.array(sorted(v.values())) for k, v in out.items()}
np.savez_compressed(Path(__file__).parent / "heated_cavity.npz", **out)
for k, v in out.items():
    print(k, len(v), v[[0, len(v) // 2, -1]].round(4).tolist(), "mean %.4f" % np.trapz(v[:, 1], v[:, 0]))
