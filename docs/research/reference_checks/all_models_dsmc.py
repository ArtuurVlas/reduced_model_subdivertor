"""All models against our own particle simulation of real D2 collisions (hot_molecules/hot_dsmc.py: cross section measured or from the literature, no BGK): pumped fraction and mean density.
Not EIRENE, two geometries, 300 K and hot inflow. The simulated values are recorded ones (finest cells that were run). Same settings for all: 24 directions over half a turn, 28 speeds.
Environment ONLY=8: only the models whose number is in it. RATIO: width of the temperature groups (default 2). COLD: how the cold gas collides with itself in model 8 (es, shakhov, bgk).
Usage: OMP_NUM_THREADS=1 python3 all_models_dsmc.py <out.json> <case numbers ...>"""
import json, os, sys, time
from math import sqrt
from pathlib import Path
import numpy as np
W = str(Path(__file__).resolve().parents[3]); sys.path.insert(0, W)
from collisions import dvm, fluid, groups, hot
from collisions.gas import rate_d2
from radiosity.geometry import load_geometry
J = "jt60sa_subdivertor"            # geometry, Kn (n = 9e19 / Kn at 300 K), T [K] and share of the hot part of the flux, simulated: pumped, gate 1, gate 2, mean density
CASES = [(J, 3, 300, 0, (.2321, .4267, .3412), 1.759e19), (J, 1, 300, 0, (.2415, .42, .3385), 5.372e19), (J, .3, 300, 0, (.2657, .4041, .3302), 1.89e20), (J, .1, 300, 0, (.2926, .3909, .3164), 6.014e20), ("step", .3, 300, 0, (.2681, .35, .3819), 2.418e20),
         (J, 1, 20000, .02, (.2412, .42, .3388), 5.319e19), (J, 3, 20000, .12, (.2335, .4258, .3407), 1.723e19), (J, 1, 20000, .12, (.244, .4187, .3372), 5.103e19), (J, .3, 20000, .12, (.271, .4012, .3278), 1.539e20), (J, 1, 3000, .3, (.2556, .4103, .3341), 5.128e19), ("step", 1, 20000, .12, (.2637, .3473, .389), 6.216e19)]
out = {}; RATIO = float(os.environ.get("RATIO", 2)); COLD = {"es": dict(es=True), "shakhov": dict(es=False), "bgk": dict(es=False, prandtl=1.)}[os.environ.get("COLD", "es")]; tab = json.load(open(W + "/docs/research/reference_checks/hot_molecules/cross_section.json"))
def table():        # the simulation scatters evenly in all directions with this table; real D2 does not, so its momentum exchange differs a little from the published one
    keep = hot.ENERGY, hot.CROSS, groups.self_rate; hot.ENERGY, hot.CROSS = np.array(tab["energy"]), 1e-20 * np.array(tab["cross"]); groups.self_rate = hot._self_rate()
    try: return groups.solve(geo, h, gas, ratio=RATIO, mesh=mesh, **COLD, **kw)
    finally: hot.ENERGY, hot.CROSS, groups.self_rate = keep
for i in map(int, sys.argv[2:]):
    name, Kn, T, share, ref, n_ref = CASES[i]; geo = load_geometry(W + "/geometries/%s.toml" % name); h = .015 if name == J else .025; n = 9e19 / Kn
    gas = {g: [{"n": n * (1 - share), "T": 300.}] + ([{"n": n * share * sqrt(300 / T), "T": float(T)}] if share else []) for g in ("gate1", "gate2")}; mesh = None; o = out[i] = {}
    kw = dict(D=24, tol=1e-5); one = lambda **k: dvm.solve(geo, h, gas, S=28, mesh=mesh, accelerate=k["rate"] != 0, **k, **kw)
    models = [("1 no collisions", lambda: one(rate=0)), ("2 fluid", None), ("3 BGK, EIRENE's rate", lambda: one(rate=dvm.RATE_EIRENE)), ("4 BGK, real D2", lambda: one(rate=rate_d2)), ("5 Shakhov, real D2", lambda: one(rate=rate_d2, prandtl=2 / 3)),
              ("6 ES-BGK, real D2", lambda: one(rate=rate_d2, prandtl=2 / 3, es=True))] + ([("7 two gases, ES-BGK", lambda: hot.solve(geo, h, gas, prandtl=2 / 3, es=True, mesh=mesh, **kw)), ("8 temperature groups", lambda: groups.solve(geo, h, gas, ratio=RATIO, mesh=mesh, **COLD, **kw)), ("8b same, cross section of the simulation", table)] if share else [])
    models = [x for x in models if x[0][0] in os.environ.get("ONLY", x[0][0])]
    print("%s Kn %g, %g of the flux at %g K | particle simulation %s" % (name, Kn, share, T, ref), flush=True)
    for m, f in models:
        t = time.perf_counter()
        try:
            if f is None:
                if share: raise RuntimeError("not possible: one temperature only")
                for relax, k in ((1., 60), (.5, 120), (.2, 200)):
                    try: s = fluid.solve(geo, h, {g: v[0] for g, v in gas.items()}, rate=float(rate_d2(300.)), relax=relax, outer=k); break
                    except RuntimeError as x: s, why = None, str(x)
                if s is None: raise RuntimeError(why)
                w = s["area"]
            else:
                s = f(); mesh = s["mesh"]; w = mesh.area
        except RuntimeError as x:
            o[m] = dict(failed=str(x)); print("   %-22s %s" % (m, x), flush=True); continue
        t = time.perf_counter() - t; v = np.array([float(x) for x in s["fractions"].values()]); e = 100 * (v / ref - 1); d = 100 * (np.average(s["n"], weights=w) / n_ref - 1)
        o[m] = dict(model=v.tolist(), error=e.tolist(), n_mean=float(d), time=t); print("   %-22s pumped %.4f (%+5.1f %%), gates %+5.1f %+5.1f %%, mean density %+5.1f %%, %.1f s" % (m, v[0], *e, d, t), flush=True)
json.dump(out, open(sys.argv[1], "w"), indent=1)
