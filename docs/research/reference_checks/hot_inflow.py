"""Hot, drifting gas at both gates of the sub-divertor (made-up numbers, not a plasma case). Arguments: mesh size [m], D, S, gate Kn values."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from radiosity.geometry import load_geometry
from collisions import dvm
geo = load_geometry(str(Path(__file__).resolve().parents[3] / "geometries/jt60sa_subdivertor.toml")); A = {"gate1": .5, "gate2": .5}
h, D, S = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); s = None
for Kn in map(float, sys.argv[4:]):
    n = 9e19 / Kn; rate = 0 if np.isinf(Kn) else dvm.RATE_EIRENE; n = 9e18 if rate == 0 else n
    s = dvm.solve(geo, h, {"gate1": {"n": n, "T": 1500., "V": (-500., -500., 0.)}, "gate2": {"n": n, "T": 1000., "V": (300., -500., 0.)}}, rate=rate, absorbance=A, T_reflect={g: 300. for g in A}, D=D, S=S, mesh=s and s["mesh"], accelerate=rate > 0)
    e = [(s["gates"][g]["flux"] * s["gates"][g]["energy"]).sum() / s["gates"][g]["flux"].sum() / (2 * dvm.K_B) for g in A]
    print("mesh %g D %d S %d Kn %g" % (h, D, S, Kn), [round(float(x), 4) for x in s["fractions"].values()], "balance-1 %.0e" % (s["balance"] - 1), "gas T %.0f..%.0f mean %.0f K" % (s["T"].min(), s["T"].max(), np.average(s["T"], weights=s["mesh"].area * s["n"])),
          "| returning molecules: energy as at %.0f / %.0f K" % tuple(e), "| sweeps", s["sweeps"], "%.0f s" % s["time_solve"], flush=True)
