"""Fields of the creep channel (case D5, Kn 10) from the downloaded Boltzmann-SI files to creep_channel.npz. Argument: folder with the files. Run with python3 -I.
Rows of both arrays: x, y, dx, dy (units of h, x from the left end of reservoir 1, y from the centre line), n / n1, ux, uy / sqrt(2 k T1 / m), T / T1."""
import sys
from pathlib import Path

import numpy as np

d = Path(sys.argv[1])
b = np.loadtxt(d / "D5_boltzmann_fields.csv", delimiter=",", skiprows=1).T
c = np.loadtxt(d / "D5_dsmc_channel.dat", comments="%").T          # id x y ux uy uz T P Pxx n samples
v1, k, T1, p1 = 353.48, 1.380649e-23, 300.0, 696.75
one = np.ones(c.shape[1])
dsmc = np.array([c[1] * 1e6, c[2] * 1e6 - 5, .05 * one, .05 * one, c[9] / (p1 / (k * T1)), c[3] / v1, c[4] / v1, c[6] / T1])
print("DSMC x", dsmc[0].min(), dsmc[0].max(), "y", dsmc[1].min(), dsmc[1].max(), "mean flow", (dsmc[4] * dsmc[5]).mean())
ch = (b[0] > 10) & (b[0] < 15)
print("Boltzmann mean flow", 2 * (b[4] * b[5] * b[2] * b[3])[ch].sum() / 5, "y", b[1].min(), b[1].max())
np.savez_compressed(Path(__file__).with_name("creep_channel.npz"), boltzmann=np.array([b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[8]]).astype("f4"), dsmc=dsmc.astype("f4"))
