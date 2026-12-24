"""Discontinuous Galerkin solver (collisions/dvm.py) on the sub-divertor. Arguments: mesh size [m], D, Kn values from high to low
(each starts from the one before)."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from radiosity.geometry import load_geometry
from collisions.dvm import solve
geo = load_geometry(str(Path(__file__).resolve().parents[3] / "geometries/jt60sa_subdivertor.toml")); A = {"gate1": .5, "gate2": .5}
h, D = float(sys.argv[1]), int(sys.argv[2]); g = lambda n: {i: {"n": n, "T": 300.} for i in A}; ks = ("pumped", "gate1", "gate2")
f = solve(geo, h, g(9e18), rate=0, absorbance=A, D=D)
print("mesh %g cells %d D %d: free" % (h, f["mesh"].K, D), [round(float(f["fractions"][i]), 5) for i in ks], "(view factors 0.36046 0.34306 0.29648) balance-1 %.0e, %.1f s, gmres" % (f["balance"] - 1, f["time_solve"]), f["gmres"], flush=True)
s = None
for Kn in map(float, sys.argv[3:]):
    s = solve(geo, h, g(9e19 / Kn), absorbance=A, mesh=f["mesh"], start=s)
    print("Kn %g" % Kn, [round(float(s["fractions"][i]), 5) for i in ks], "change x1e5", [round(1e5 * float(s["fractions"][i] - f["fractions"][i])) for i in ks], "balance-1 %.0e, %.0f s, gmres" % (s["balance"] - 1, s["time_solve"]), s["gmres"], "sweeps", s["sweeps"], "residual %.0e" % s["history"][-1], flush=True)
