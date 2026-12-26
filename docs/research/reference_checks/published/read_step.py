"""Backward-facing step at Kn 0.01: the maps of the Boltzmann-SI interactive benchmark (benchmark/data/step_vhs_kn001.json, spacing H/40) averaged over 2 x 2 cells -> step.npz. Argument: the file. Run with python3 -I.
Arrays [quantity rho ux uy T][iy][ix], 20 x 100 cells of H/20; units density at the inlet, sqrt(R T_w), T_w. nan inside the step."""
import json
import sys
from pathlib import Path

import numpy as np

f = json.loads(Path(sys.argv[1]).read_text())
out = {}
for who in ("dsmc", "fsm", "shk"):
    m = np.array([[[np.nan if v is None else v for v in row] for row in f["maps"][who][q]] for q in ("rho", "ux", "uy", "T")], float)
    m[3] += 1
    out[who] = m.reshape(4, 20, 2, 100, 2).mean((2, 4)).astype("f4")
    print(who, f["series"][who], "| flow at x = 0.15-0.2 H: %.4f" % (np.nansum((m[0] * m[1])[:, 6:8]) / 2 / 40))
np.savez_compressed(Path(__file__).with_name("step.npz"), **out)
