"""Square cylinder at Mach 5 (Su et al., arXiv 1901.01865, figures Stagnation_{T,U,RHO}.pdf and Square_surface.pdf) -> cylinder.npz, read from the drawing instructions (pdf_paths.py), axes from the tick marks.
{T,u,rho}_{boltzmann,dsmc}: (x from -2.45 to -0.5 before the front face, value); {Pn,Pt}_{boltzmann,dsmc}: (distance along the surface from the stagnation point, value). DSMC: Chen et al. 2017, another group.
Usage: python3 read_cylinder.py <folder with su_Stagnation_T.json ...>"""
import json
import sys
from pathlib import Path

import numpy as np

folder, out = Path(sys.argv[1]), {}
load = lambda f: [np.array([p for q in s for p in q]) for _, _, _, s, _ in json.loads((folder / f"su_{f}.json").read_text())["paths"]]
mid = lambda a: (a.min(0) + a.max(0)) / 2
scale = lambda v, a, b, A, B: A + (v - a) / (b - a) * (B - A)
for name, f, k, x, y in (("T", "Stagnation_T", 0, (154.1, 496.8), (44.4, 450.98, 9)), ("u", "Stagnation_U", 0, (148.91, 491.61), (44.4, 450.98, 5)), ("rho", "Stagnation_RHO", 1, (368.93, 17.2), (44.41, 450.98, 25))):
    p = load(f)
    conv = lambda a: np.column_stack([scale(a[:, k], *x, -2, -.5), scale(a[:, 1 - k], y[0], y[1], 0, y[2])])
    out[f"{name}_boltzmann"] = conv(next(a for a in p if len(a) > 100))
    d = conv(np.array([mid(a) for a in p[1:42]]))
    out[f"{name}_dsmc"] = d[(d[:, 0] < -.45) & (np.abs(d[:, 0] + 1.4) < 1.1)]
p = load("Square_surface")
for name, lines, marks, x0, y in (("Pn", (18, 19, 20), (21, 81), 49.0, 334), ("Pt", (104, 105, 106), (107, 167), 505.5, 1)):
    pitch = (373.01 - 63.58) / 40 if name == "Pn" else (373.01 - 74.01) / 8                       # labels sit at the same height above their ticks
    top = 379.16                                                                          # tick of the largest label: 40 and 8
    conv = lambda a: np.column_stack([(a[:, 0] - x0) / 380.5 * 2, (40 if name == "Pn" else 8) - (top - a[:, 1]) / pitch])
    out[f"{name}_boltzmann"] = np.concatenate([conv(p[i]) for i in lines])
    out[f"{name}_dsmc"] = conv(np.array([mid(a) for a in p[marks[0]:marks[1]]]))
np.savez_compressed(Path(__file__).parent / "cylinder.npz", **out)
for k, v in out.items():
    print(k, len(v), v[0].round(4), v[len(v) // 2].round(4), v[-1].round(4), "max", v[:, 1].max().round(3))
