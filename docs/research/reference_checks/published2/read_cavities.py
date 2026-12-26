"""Line profiles of the thermally driven and the lid-driven cavity out of the vector figures of two papers -> cavities.npz.
Su et al. (arXiv 1901.01865, figures ThermalCavity_Kn01/05/1.pdf, LidCavity2.pdf) and Jaiswal et al. (arXiv 1809.10186, cavity/*.pdf, lidCavity/*.pdf), first turned into json by pdf_paths.py.
Axis: the drawn ticks; the numbers at the ticks are typed over from the figure (a minus sign is not in the text layer). Argument: folder with the json files (su_<figure>.json, ja_<folder>_<figure>.json)."""
import json
import sys
from pathlib import Path

import numpy as np

folder, out = Path(sys.argv[1]), {}
# per panel a..l: quantity, position along (y = vertical line, x = horizontal line), lowest tick, step
SU = {"Kn01": "T y .98 .01|T x .97 .01|Pxy y -.1 .05|Pxy x -.1 .025|qx y -1 .2|qx x -1 .2|qy y 0 .5|qy x 0 .5|ux y -4 2|ux x -4 2|uy y -4 2|uy x -4 2",
      "Kn05": "T y .975 .005|T x .97 .005|Pxy y -.15 .05|Pxy x -.15 .05|qx y -1.2 .2|qx x -1.2 .2|qy y 0 .5|qy x 0 .5|ux y -1 1|ux x -1 .5|uy y -1.5 .5|uy x -2 1",
      "Kn1": "T y .975 .005|T x .97 .005|Pxy y -.2 .1|Pxy x -.2 .05|qx y -1.4 .2|qx x -1.4 .2|qy y 0 .5|qy x 0 .5|ux y -1 .5|ux x -1 .5|uy y -1 .5|uy x -2 .5"}
SCALE = {"T": 1, "Pxy": 1e-2, "qx": 1e-2, "qy": 1e-2, "ux": 1e-4, "uy": 1e-4}


def box(p):
    a = np.array([q for s in p[3] for q in s])
    return a[:, 0].min(), a[:, 0].max(), a[:, 1].min(), a[:, 1].max()


def mpl_panels(paths):
    """matplotlib: every panel starts with its white background; returns [(ticks x, ticks y, coloured paths)]"""
    b = [box(p) for p in paths]
    start = [i for i, p in enumerate(paths) if p[0] == "f" and len(p[3][0]) == 5 and p[2][0] in (0.0, 1.0) and b[i][1] - b[i][0] > 100 and i > 0 and paths[i + 1][0] == "B"]
    res = []
    for i, j in zip(start, start[1:] + [len(paths)]):
        x = sorted({round(b[k][0], 2) for k in range(i, j) if paths[k][0] == "B" and b[k][1] - b[k][0] < .01 and 3 < b[k][3] - b[k][2] < 4})
        y = sorted({round(b[k][2], 2) for k in range(i, j) if paths[k][0] == "B" and b[k][3] - b[k][2] < .01 and 3 < b[k][1] - b[k][0] < 4})
        res.append((x, y, [k for k in range(i + 1, j) if paths[k][0] in "SBf" and k > i + len(x) + len(y)]))
    return res, b


def axis(ticks, first, step):
    return lambda v: first + step * (np.asarray(v) - ticks[0]) / ((ticks[-1] - ticks[0]) / (len(ticks) - 1))


if __name__ == "__main__":
    for case, spec in SU.items():
        paths = json.loads((folder / f"su_ThermalCavity_{case}.json").read_text())["paths"]
        panels, b = mpl_panels(paths)
        assert len(panels) == 12, len(panels)
        for (tx, ty, ks), s in zip(panels, spec.split("|")):
            q, along, first, step = s.split()
            assert len(tx) == 6
            assert np.ptp(np.diff(ty)) < .05
            X, Y = axis(tx, 0, .1), axis(ty, float(first), float(step))
            lines = [k for k in ks if paths[k][0] == "S" and paths[k][1] == 2.0 and len(paths[k][3][0]) > 10]
            dots = [k for k in ks if paths[k][0] == "S" and paths[k][1] == 1.0 and len(paths[k][3][0]) > 7 and 5.5 < b[k][1] - b[k][0] < 6.5]
            assert len(lines) == 4 and len(dots) % 4 == 0, (case, s, len(lines), len(dots))
            style = {0: 0, 7.4: 1, 2.0: 2, 12.8: 3}                                       # solid .1, dashed .2, dotted .3, dash-dotted .4
            order = [style[paths[k][4][0] if paths[k][4] else 0] for k in lines]
            assert order == [0, 1, 2, 3], order
            dg = np.array([np.array(paths[k][3][0]) for k in lines])
            out[f"thermal_su_{case}_{q}_{along}_dg"] = np.stack([X(dg[..., 0]), Y(dg[..., 1]) * SCALE[q]], -1)
            c = np.array([[(b[k][0] + b[k][1]) / 2, (b[k][2] + b[k][3]) / 2] for k in dots]).reshape(4, -1, 2)
            out[f"thermal_su_{case}_{q}_{along}_fdm"] = np.stack([X(c[..., 0]), Y(c[..., 1]) * SCALE[q]], -1)
    # lid-driven, Su: panel a u1(x2) with the value on the horizontal axis, panel b u2(x1)
    paths = json.loads((folder / "su_LidCavity2.json").read_text())["paths"]
    panels, b = mpl_panels(paths)
    for (tx, ty, ks), (name, X, Y) in zip(panels, (("ux", (-.1, .1), (0, .2)), ("uy", (0, .2), (-.2, .1)))):
        fx, fy = axis(tx, *X), axis(ty, *Y)
        lines = [k for k in ks if paths[k][0] == "S" and paths[k][1] == 2.0 and len(paths[k][3][0]) > 10]
        dots = [k for k in ks if paths[k][0] == "S" and paths[k][1] == 1.0 and len(paths[k][3][0]) > 7 and 5.5 < b[k][1] - b[k][0] < 6.5]
        print("lid", name, len(tx), len(ty), [len(paths[k][3][0]) for k in lines], [paths[k][4] for k in lines], len(dots))
        for i, k in enumerate(lines):
            a = np.array(paths[k][3][0]); out[f"lid_su_{name}_{i}_dg"] = np.column_stack([fx(a[:, 0]), fy(a[:, 1])])
        a = np.array([[(b[k][0] + b[k][1]) / 2, (b[k][2] + b[k][3]) / 2] for k in dots])
        out[f"lid_su_{name}_dsmc"] = np.column_stack([fx(a[:, 0]), fy(a[:, 1])])
    # Tecplot figures of Jaiswal: frame 54.24..540.24 (or 49.24.., read from the lines), labels in the text layer
    for f in sorted(folder.glob("ja_*.json")):
        d = json.loads(f.read_text())
        kind, q, direction = f.stem.split("_")[1:4]
        lab = []
        for t, x, y in d["text"]:
            try:
                lab.append((float(t.replace("\xad", "-")), x, y))
            except ValueError:
                pass
        ys = [(v, y) for v, x, y in lab if x < 48 and v != 2 or (x < 48 and x > 12)]
        yb = [box(p) for p in d["paths"]]
        bottom = [k for k, p in enumerate(d["paths"]) if p[0] == "S" and abs(yb[k][3] - yb[k][2]) < .05 and yb[k][1] - yb[k][0] > 400]
        x0, x1, y0 = yb[bottom[0]][0], yb[bottom[0]][1], yb[bottom[0]][2]
        low = min(ys, key=lambda a: a[1])
        A = np.polyfit([y for v, y in ys], [v for v, y in ys], 1)
        top = {"cavity": .5, "lidCavity": 1.0}[kind]
        X, Y = (lambda v: (np.asarray(v) - x0) / (x1 - x0) * top), (lambda v: np.polyval(A, np.asarray(v) - y0 + low[1]))
        colours = [[0, 0, 0], [.176025, .176025, 1.0], [0, .824219, 0], [.824219, 0, 0]]
        same = lambda c, e: len(c) == 3 and np.abs(np.array(c) - e).max() < .01
        for i, c in enumerate(colours):
            for style, dash in (("fine", False), ("coarse", True)):
                pts = [np.array(p[3][0]) for k, p in enumerate(d["paths"]) if p[0] == "S" and same(p[2], c) and bool(p[4]) == dash and len(p[3]) == 1 and len(p[3][0]) > 2 and yb[k][1] - yb[k][0] > 10]
                if pts:
                    a = np.concatenate(pts); out[f"{'thermal' if kind == 'cavity' else 'lid'}_ja_{q}_{'x' if direction == 'hor' else 'y'}_{i}_{style}"] = np.column_stack([X(a[:, 0]), Y(a[:, 1])])
            pts = [yb[k] for k, p in enumerate(d["paths"]) if p[0] == "f" and same(p[2], c) and 5 < yb[k][1] - yb[k][0] < 11]
            out[f"{'thermal' if kind == 'cavity' else 'lid'}_ja_{q}_{'x' if direction == 'hor' else 'y'}_{i}_dsmc"] = np.array([[X((a[0] + a[1]) / 2), Y((a[2] + a[3]) / 2)] for a in pts])
        print(f.stem, "frame", x0, x1, y0, "offset", round(low[1] - y0, 2), [v for v, y in ys][:12])
    np.savez_compressed(Path(__file__).parent / "cavities.npz", **out)
    for k, v in list(out.items())[::12]:
        print(k, v.shape)
