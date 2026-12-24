"""Sub-divertor with walls at another temperature than the 300 K inflow. Arguments: wall T [K], mesh size [m], D, S, Prandtl number, gate Kn values (inf: no collisions)."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from radiosity.geometry import load_geometry
from collisions import dvm
geo = load_geometry(str(Path(__file__).resolve().parents[3] / "geometries/jt60sa_subdivertor.toml")); A = {"gate1": .5, "gate2": .5}; m = None
Tw, h, D, S, pr = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
for back in ("inflow", "wall"):                  # temperature of what the gates send back
    for Kn in map(float, sys.argv[6:]):
        rate = 0 if np.isinf(Kn) else dvm.RATE_EIRENE
        s = dvm.solve(geo, h, {g: {"n": 9e19 / min(Kn, 10), "T": 300.} for g in A}, rate=rate, absorbance=A, D=D, S=S, mesh=m, accelerate=rate > 0,
                      T_wall=Tw, T_reflect=None if back == "inflow" else {g: Tw for g in A}, tol=1e-5, prandtl=pr); m = s["mesh"]
        w = m.area
        print("walls %g K, gates send back at T of %s, mesh %g D %d S %d Pr %.2f Kn %g" % (Tw, back, h, D, S, pr, Kn), [round(float(x), 4) for x in s["fractions"].values()],
              "mean T %.0f K, p %.4g Pa" % (np.average(s["T"], weights=w), np.average(s["n"] * dvm.K_B * s["T"], weights=w)), "balance-1 %.0e, %.1f s" % (s["balance"] - 1, s["time_solve"]), flush=True)
