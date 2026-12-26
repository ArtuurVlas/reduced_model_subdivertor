"""Cavity Benchmark v1.1 (Roohi 2026, doi 10.5281/zenodo.25310432, CC BY 4.0): centre-line profiles and 20 x 20 block means of the 80 x 80 maps -> cavity.npz.
Arguments: folder with the five cav_*_hs.h5. Needs h5py (module h5py/3.12.1-foss-2024a). Maps are [iy][ix] of (q - rest) / U, units L, sqrt(R T0), mean density, T0."""
import sys
from pathlib import Path
import h5py
import numpy as np
out, Q = {}, ("rho", "ux", "uy", "T", "sxy", "qx", "qy")
for case in ("d01", "d1", "d10", "f1", "f2"):
    with h5py.File(Path(sys.argv[1]) / f"cav_{case}_hs.h5") as f:
        for who in ("reference", "dvm"):
            m = np.stack([f[f"maps/{who}/{q}"][()] for q in Q])
            out[f"{case}_{who}_blocks"] = m.reshape(7, 20, 4, 20, 4).mean((2, 4)).astype(np.float32)
            out[f"{case}_{who}_x_half"] = m[:, :, 39:41].mean(2).astype(np.float32)            # along y at x = 1/2
            out[f"{case}_{who}_y_half"] = m[:, 39:41].mean(1).astype(np.float32)               # along x at y = 1/2
        print(case, dict(f.attrs), "ux min on x = 1/2: %.4f, reference; %.4f, dvm" % (out[f"{case}_reference_x_half"][1].min(), out[f"{case}_dvm_x_half"][1].min()))
np.savez_compressed(Path(__file__).parent / "cavity.npz", quantities=np.array(Q), **out)
