"""Fluid model with slip against the DG solver on the same mesh. Arguments: mesh size [m], Kn values from high to low."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from radiosity.geometry import load_geometry
from collisions import dvm, fluid
geo = load_geometry(str(Path(__file__).resolve().parents[3] / "geometries/jt60sa_subdivertor.toml")); A = {"gate1": .5, "gate2": .5}
h = float(sys.argv[1]); ks = ("pumped", "gate1", "gate2"); s = None; mesh = None
for Kn in map(float, sys.argv[2:]):
    g = {i: {"n": 9e19 / Kn, "T": 300.} for i in A}
    s = dvm.solve(geo, h, g, absorbance=A, mesh=mesh, start=s, D=48, tol=1e-5); mesh = s["mesh"]
    for inertia in (True, False):
        try:
            f = fluid.solve(geo, h, g, absorbance=A, inertia=inertia)
        except RuntimeError as e:
            print("Kn %g inertia %s:" % (Kn, inertia), e, flush=True); continue
        w = f["area"]; d = f["n"] / s["n"] - 1; du = f["u"] - s["u"]; rms = lambda x: np.average(x, weights=w)**.5
        print("Kn %g inertia %d fluid" % (Kn, inertia), [round(float(f["fractions"][i]), 4) for i in ks], "kinetic", [round(float(s["fractions"][i]), 4) for i in ks],
              "| density mean %+.1f %% rms %.1f %% | velocity rms %.0f of %.0f m/s | balance-1 %.0e, %d steps, %.1f s" % (100 * np.average(d, weights=w), 100 * rms(d**2), rms((du**2).sum(1)), rms((s["u"]**2).sum(1)), f["balance"] - 1, len(f["history"]), f["time"]), flush=True)
