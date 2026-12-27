"""BGK solutions of the same cavities (Boltzmann-SI interactive benchmark, benchmark/data/cav_*_bgk.json: discrete velocities, finite volumes, 128 x 128 cells) -> cavity_bgk.npz, laid out as cavity.npz.
Argument: folder with the files. Run with python3 -I."""
import json
import sys
from pathlib import Path

import numpy as np

out, Q = {}, ("rho", "ux", "uy", "T", "sxy", "qx", "qy")
for case in ("d01", "d1", "d10", "f1"):
    f = json.loads((Path(sys.argv[1]) / f"cav_{case}_bgk.json").read_text())
    m = np.array([f["maps"]["ref"][q] for q in Q], float)
    out[f"{case}_ref_blocks"] = m.reshape(7, 20, 4, 20, 4).mean((2, 4)).astype("f4")
    out[f"{case}_ref_x_half"], out[f"{case}_ref_y_half"] = m[:, :, 39:41].mean(2).astype("f4"), m[:, 39:41].mean(1).astype("f4")
    print(case, f["series"]["ref"], "ux min %.4f" % out[f"{case}_ref_x_half"][1].min())
np.savez_compressed(Path(__file__).with_name("cavity_bgk.npz"), quantities=np.array(Q), **out)
