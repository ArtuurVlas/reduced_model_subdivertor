"""DG solver against Navier-Stokes with slip (collisions/fluid.py, isothermal) as Kn falls: fractions, net flow per opening, density and velocity field, on the same mesh.
Arguments: real | weak (pump 0.02, gate 2 at 98 % of gate 1: small flow, where the condition at the gates holds), mesh size [m], Kn values from high to low. 300 K, BGK."""
import sys, time, warnings
from pathlib import Path
import numpy as np
W = str(Path(__file__).resolve().parents[3]); sys.path.insert(0, W)
from radiosity.geometry import load_geometry
from collisions import dvm, fluid
warnings.simplefilter("ignore"); geo = load_geometry(W + "/geometries/jt60sa_subdivertor.toml"); A = {"gate1": .5, "gate2": .5}; case, h = sys.argv[1], float(sys.argv[2]); s = mesh = None; z = .3 if case == "real" else .02; r2 = 1. if case == "real" else .98
for Kn in map(float, sys.argv[3:]):
    n = 9e19 / Kn; g = {"gate1": {"n": n, "T": 300.}, "gate2": {"n": r2 * n, "T": 300.}}; t = time.time()
    s = dvm.solve(geo, h, g, absorbance=A, mesh=mesh, start=s, D=32, S=12, tol=1e-6, accelerate=True, zeta_pump=z); mesh = s["mesh"]; tk = time.time() - t; w = mesh.area
    P = mesh.panels; L = {q: P["length"][P["label"] == q].sum() for q in A}; tot = L["gate1"] + r2 * L["gate2"]; share = np.array([0, L["gate1"] / tot, r2 * L["gate2"] / tot]); fk = np.array([float(x) for x in s["fractions"].values()]) - share
    f = None
    for relax, o in ((1., 60), (.5, 120), (.2, 200)):
        try: f = fluid.solve(geo, h, g, absorbance=A, zeta_pump=z, relax=relax, outer=o); break
        except RuntimeError as e: msg = str(e)
    if f is None: print("%s Kn %g: kinetic net %s | fluid: %s" % (case, Kn, fk.round(5), msg), flush=True); continue
    ff = np.array([float(x) for x in f["fractions"].values()]) - share; d = 100 * (f["n"] / s["n"] - 1); du = np.hypot(*(f["u"] - s["u"]).T); rms = lambda x: np.average(x**2, weights=w)**.5; um = rms(np.hypot(*s["u"].T))
    print("%s Kn %-5g mfp/45 mm %.2g | net flow per inflow (pump, gate 1, gate 2): kinetic %s fluid %s, relative error %s %% | n: mean %+.2f rms %.2f worst %+.1f %% | u: rms error %.1f of %.1f m/s (%.0f %%) | T kinetic %.0f..%.0f K | change left %.0e, kinetic %.0f s, fluid %.0f s"
          % (case, Kn, .54 * n * Kn / 9e19 * Kn / np.average(s["n"] / n, weights=w), fk.round(5), ff.round(5), (100 * (ff / fk - 1)).round(1), np.average(d, weights=w), rms(d), d[abs(d).argmax()], rms(du), um, 100 * rms(du) / um, s["T"].min(), s["T"].max(), f["history"][-1], tk, f["time"]), flush=True)
