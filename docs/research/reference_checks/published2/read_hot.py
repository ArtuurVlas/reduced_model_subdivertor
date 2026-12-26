"""Profiles between plates at a temperature ratio of 4 and 10, and through shock waves, out of the figures of two papers -> hot.npz.
Hu, Cai & Wang (arXiv 1910.09355, images/*.eps through eps_paths.py) and Su et al. (arXiv 1901.01865, SW_U_T_rho.pdf through pdf_paths.py).
Plates: x / L in -0.5..0.5, density [kg/m^3], temperature [K], normal stress [Pa], heat flux [W/m^2]. Shocks of Hu: x [m]; of Su: x in free paths, quantities from 0 (one side) to 1. Argument: folder with the json files (hu_*.json, su_SW_U_T_rho.json)."""
import json
import re
import sys
from pathlib import Path

import numpy as np

from read_cavities import axis, box, mpl_panels

folder, out = Path(sys.argv[1]), {}


def matlab(name):
    """(paths, X, right, left): the axes as functions of the drawing coordinates; right axis None if there is one scale only."""
    d = json.loads((folder / f"hu_{name}.json").read_text())
    p = d["paths"]
    b = [box(q) if q[3] and any(q[3]) else (0, 0, 0, 0) for q in p]
    x0, x1, y0, y1 = next(b[i] for i, q in enumerate(p) if i > 1 and q[0] == "f")          # white area of the plot
    lab = [(float(t), x, y) for t, x, y in d["text"] if re.fullmatch(r"-?\d+\.?\d*", t)]
    X = [(v, x) for v, x, y in lab if abs(y - (y1 + 4)) < 1.5]
    left = [(v, y) for v, x, y in lab if abs(x - (x0 - 4)) < 1.5]
    right = [(v, y) for v, x, y in lab if abs(x - (x1 + 4)) < 1.5]
    fit = lambda a: np.polyfit([c for _, c in a], [v for v, _ in a], 1) if len(a) > 2 else None
    ok = lambda a: a is None or True
    for a in (X, left, right):
        if len(a) > 2:
            k = fit(a)
            assert np.abs(np.polyval(k, [c for _, c in a]) - [v for v, _ in a]).max() < 2e-3 * np.ptp([v for v, _ in a]), (name, a)
    power = [float(d["text"][i + 1][0]) for i, t in enumerate(d["text"]) if t[0] == "10" and d["text"][i - 1][0] == "#"]
    return p, b, fit(X), fit(left), fit(right), power


for case in ("Twr4Kn01", "Twr4Kn05", "Twr4Kn25", "Twr10Kn05", "Twr10Kn25"):
    M = {"Kn01": 20, "Kn05": 30, "Kn25": 40}[case[-4:]]
    for q, name in (("rho", "density"), ("T", "temperature"), ("P", "stress_x"), ("q", "heatflux")):
        p, b, X, Y, _, power = matlab(f"fourier_{case}_{name}_binary_OM{M}")
        f = 10.0**power[0] if power else 1.0
        dots = np.array([[(b[i][0] + b[i][1]) / 2, (b[i][2] + b[i][3]) / 2] for i, a in enumerate(p) if a[0] == "S" and len(a[3]) == 1 and len(a[3][0]) == 9 and 4 < b[i][1] - b[i][0] < 6])
        inside = dots[:-1]                                                                # the last one belongs to the legend
        out[f"plates_{case}_{q}_dsmc"] = np.column_stack([np.polyval(X, inside[:, 0]), f * np.polyval(Y, inside[:, 1])])
        for a in p:
            if a[0] == "S" and len(a[3]) == 1 and len(a[3][0]) > 100:
                c = np.array(a[3][0])
                m0 = {(0.0, 0.0, 1.0): 5, (1.0, 0.0, 0.0): 15}.get(tuple(a[2]), 10)
                out[f"plates_{case}_{q}_M{m0}"] = np.column_stack([np.polyval(X, c[:, 0]), f * np.polyval(Y, c[:, 1])])
        print(case, q, len(inside), "power", power, out[f"plates_{case}_{q}_dsmc"][[0, -1]].tolist(), [k[-3:] for k in out if k.startswith(f"plates_{case}_{q}_M")])
for ma in ("65", "90"):
    for pair, name in ((("rho", "T"), "density_temperature"), (("q", "P"), "stess_heatflux")):
        p, b, X, L, Rr, power = matlab(f"shock_Ma{ma}_{name}_binary_OM20")
        # x / free path (label drawn with the symbol font); circles and blue: left scale, squares and red: right scale
        for (q, scale, corner, colour), f in zip(((pair[0], L, 9, (0.0, 0.0, 1.0)), (pair[1], Rr, 5, (1.0, 0.0, 0.0))), (10.0**power[0], 1.0)):
            dots = np.array([[(b[i][0] + b[i][1]) / 2, (b[i][2] + b[i][3]) / 2] for i, a in enumerate(p) if a[0] == "S" and len(a[3]) == 1 and len(a[3][0]) == corner and 3 < b[i][1] - b[i][0] < 7 and 3 < b[i][3] - b[i][2] < 7])[:-1]
            line = np.concatenate([np.array(a[3][0]) for a in p if a[0] == "S" and tuple(a[2]) == colour and len(a[3][0]) > 30])
            out[f"shock_hu_Ma{ma}_{q}_dsmc"] = np.column_stack([np.polyval(X, dots[:, 0]), f * np.polyval(scale, dots[:, 1])])
            out[f"shock_hu_Ma{ma}_{q}_M10"] = np.column_stack([np.polyval(X, line[:, 0]), f * np.polyval(scale, line[:, 1])])
            v = out[f"shock_hu_Ma{ma}_{q}_dsmc"]
            print("shock Ma", ma, q, power, len(v), v[[0, len(v) // 2, -1]].round(8).tolist(), "line", out[f"shock_hu_Ma{ma}_{q}_M10"][[0, -1]].tolist())
# Su: panel a Mach 2.05, panel b Mach 9; solid 0.81, dashed 0.72, squares DSMC, dots and thin line the experiment of Alsmeyer
paths = json.loads((folder / "su_SW_U_T_rho.json").read_text())["paths"]
panels, b = mpl_panels(paths)
for (tx, ty, ks), (ma, first) in zip(panels, (("205", -10), ("90", -15))):
    fx, fy = axis(tx, first, 5), axis(ty, 0, .2)
    lines = [k for k in ks if paths[k][0] == "S" and len(paths[k][3][0]) > 10 and b[k][1] - b[k][0] > 100]
    for j, k in enumerate(lines):
        a = np.array(paths[k][3][0])
        out[f"shock_su_Ma{ma}_line{j}"] = np.column_stack([fx(a[:, 0]), fy(a[:, 1])])
        print("Su", ma, j, paths[k][1], paths[k][2], paths[k][4], len(a), out[f"shock_su_Ma{ma}_line{j}"][[0, len(a) // 2, -1]].round(3).tolist())
    square = np.array([[(b[k][0] + b[k][1]) / 2, (b[k][2] + b[k][3]) / 2] for k in ks if paths[k][0] == "S" and len(paths[k][3][0]) == 5 and 4 < b[k][1] - b[k][0] < 9 and abs(b[k][1] - b[k][0] - b[k][3] + b[k][2]) < .1])
    out[f"shock_su_Ma{ma}_dsmc"] = np.column_stack([fx(square[:, 0]), fy(square[:, 1])]) if len(square) else np.zeros((0, 2))
    print("Su", ma, "squares", len(square))
np.savez_compressed(Path(__file__).parent / "hot.npz", **out)
