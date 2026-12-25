"""Variants of the temperature groups (collisions/groups.py) and the two-gas model against saved fields of the particle simulation (hot_dsmc.py with SAVE=): same mesh, cell by cell.
The models use the cross section table of the simulation, so what is left is the model (and the cells of the simulation). Usage: hot_fields.py <file.npz> <variant> ... (names below)"""
import json, sys, time
from math import sqrt
from pathlib import Path
import numpy as np
W = str(Path(__file__).resolve().parents[4]); sys.path.insert(0, W)
from collisions import dvm, groups, hot
from collisions.gas import rate_d2
from radiosity.geometry import load_geometry
R = np.load(sys.argv[1]); c = json.loads(str(R["case"])); geo = load_geometry(W + "/geometries/%s.toml" % c["name"]); n = 9e19 / c["Kn"]; x, T, h = c["share"], c["T"], c["h"]
tab = json.load(open(Path(__file__).with_name("cross_section.json"))); hot.ENERGY, hot.CROSS = np.array(tab["energy"]), 1e-20 * np.array(tab["cross"]); hot.self_rate = groups.self_rate = hot._self_rate()
gas = {g: [{"n": n * (1 - x), "T": 300.}, {"n": n * x * sqrt(300 / T), "T": T}] for g in ("gate1", "gate2")}; gas = c.get("gas", gas); ab = c.get("absorb"); kw = dict(D=24, tol=1e-5, rate=hot.self_rate, absorbance=ab, T_reflect={g: 300. for g in gas} if ab else None); ES, SH = dict(prandtl=2 / 3, es=True), dict(prandtl=2 / 3, es=False); mesh = None
MODELS = {"bgk": lambda: dvm.solve(geo, h, gas, S=28, accelerate=True, mesh=mesh, **kw), "es": lambda: dvm.solve(geo, h, gas, S=28, accelerate=True, mesh=mesh, **ES, **kw),
          "two_es": lambda: hot.solve(geo, h, gas, mesh=mesh, **ES, **kw), "two_bgk": lambda: hot.solve(geo, h, gas, mesh=mesh, **kw),
          "groups_es": lambda: groups.solve(geo, h, gas, mesh=mesh, **ES, **kw), "groups_bgk": lambda: groups.solve(geo, h, gas, mesh=mesh, prandtl=1., es=False, **kw), "groups_shakhov": lambda: groups.solve(geo, h, gas, mesh=mesh, **SH, **kw),
          "groups_es_1.41": lambda: groups.solve(geo, h, gas, mesh=mesh, ratio=2**.5, **ES, **kw), "eirene": lambda: dvm.solve(geo, h, gas, S=28, accelerate=True, mesh=mesh, **{**kw, "rate": dvm.RATE_EIRENE}), "groups_bgk_1.41": lambda: groups.solve(geo, h, gas, mesh=mesh, ratio=2**.5, prandtl=1., es=False, **kw)}
print("%s: simulation %s +- %s" % (c, R["fractions"].round(4), R["error"].round(4)), flush=True)
for m in sys.argv[2:]:
    t = time.time(); s = MODELS[m](); mesh = s["mesh"]; w = mesh.area; assert np.allclose(mesh.xy, R["xy"]) and (np.sort(mesh.tri, 1) == np.sort(R["tri"], 1)).all()
    f = np.array([*s["fractions"].values()]); dn = s["n"] / R["n"] - 1; dT = s["T"] / R["T"] - 1; rms = lambda v: 100 * sqrt(np.average(v**2, weights=w))
    print("   %-16s pumped %+5.1f %%  gates %+5.1f %+5.1f %%  density mean %+5.1f rms %4.1f %%  T rms %5.1f %%  %5.1f s" % (m, *(100 * (f / R["fractions"] - 1)), 100 * np.average(dn, weights=w), rms(dn), rms(dT), time.time() - t), flush=True)
