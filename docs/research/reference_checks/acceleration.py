"""DG solver with and without the fluid preconditioner. Arguments: mesh size [m], 0 or 1 (accelerate), Kn values from high to low."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from radiosity.geometry import load_geometry
from collisions import dvm
geo = load_geometry(str(Path(__file__).resolve().parents[3] / "geometries/jt60sa_subdivertor.toml")); A = {"gate1": .5, "gate2": .5}
s = None
for Kn in map(float, sys.argv[3:]):
    s = dvm.solve(geo, float(sys.argv[1]), {i: {"n": 9e19 / Kn, "T": 300.} for i in A}, absorbance=A, D=48, start=s, mesh=s and s["mesh"], accelerate=sys.argv[2] == "1")
    print("mesh", sys.argv[1], "accelerated" if sys.argv[2] == "1" else "plain", "Kn %g" % Kn, [round(float(x), 5) for x in s["fractions"].values()], "balance-1 %.0e" % (s["balance"] - 1),
          "gmres", s["gmres"], "sweeps", s["sweeps"], "residual %.0e, %.0f s" % (s["history"][-1], s["time_solve"]), flush=True)
