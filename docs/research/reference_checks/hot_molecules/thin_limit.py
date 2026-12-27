"""collisions/hot.py (hot part free, the rest with collisions) against the reviewer's DSMC with the tabulated cross section (2026-12-24-full-regime-audit.md, last section).
Run from the root: python3 docs/research/reference_checks/hot_molecules/thin_limit.py <2900 | 20000 | measured> [T_hot]
measured: inflow of coupling_test/iter1/r2 (coupling_spectrum.py)."""
import json, os, sys, time
import numpy as np
R = "docs/research/reference_checks"; sys.path[:0] = [".", R]
from collisions import dvm, groups, hot
from collisions.coupling import match, read_surfaces
from collisions.gas import rate_d2
from radiosity.constants import K_B, M_D2
from radiosity.geometry import load_geometry
if "TABLE" in os.environ:          # the cross section of the simulation in the models too, also for the cold gas
    tab = json.load(open(R + "/hot_molecules/cross_section.json")); hot.ENERGY, hot.CROSS = np.array(tab["energy"]), 1e-20 * np.array(tab["cross"]); hot.self_rate = groups.self_rate = rate_d2 = hot._self_rate()
case, T_hot = sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 2000.
DSMC = {"2900": "0.3044", "20000": "0.3024", "measured": "0.2964"}[case]      # repeated by the reviewer (2026-12-25) with this inflow and cross_section.json; before: 0.3045, 0.3052 (other cross section), 0.2943 (older inflow)
geo = load_geometry("geometries/jt60sa_subdivertor.toml"); walls = np.array([*range(39, 74), *range(75, 82), *range(89, 103)])
S = read_surfaces("/data/leuven/380/vsc38070/solps-iter/runs/JT60SA_narrow_Donly/shielded_kn2p5_nocoll/eirene_add_surfaces.input.json"); edge = [S[i][1] - S[i][0] for i in (104, 105)]
C = "/scratch/leuven/380/vsc38070/coupling_test/iter1/r2"; d = json.load(open(C + "/exchange.json" if case == "measured" else R + "/hot_molecules/below.json"))
def released(p):
    q = match(p, S); out = np.zeros(len(q))
    for i, r in zip(walls, d["made"]): out[q == i] = max(r, 0) / p["length"][q == i].sum()
    return out
if case == "measured":
    from coupling_spectrum import inflow
    down = [np.array([v[1], -v[0]]) / np.hypot(*v) for v in edge]; down = [n if n[1] < 0 else -n for n in down]
    gas = dict(zip(("gate1", "gate2"), inflow(C + "/run.log", d["skip"], d["down"], d["energy"], [np.hypot(*v) for v in edge], down, own=d["own"])[0]))
else:
    T = float(case); gas = {g: [{"n": x / np.hypot(*v) * 2 * np.sqrt(np.pi) / np.sqrt(2 * K_B * T / M_D2), "T": T}] for g, v, x in zip(("gate1", "gate2"), edge, d["down"])}
show = lambda name, f, e="": print("%-9s %-34s pumped %.4f  up %.4f %.4f %s" % (case, name, *f.values(), e), flush=True)
kw = dict(D=24, released=released); wide = dict(accelerate=True, S=28, T_max=150000. if case == "measured" else None)
if "RATIOS" in os.environ:         # only collisions/groups.py, with these group ratios; COLD=shakhov: that model instead of ES-BGK in the cold group
    for x in os.environ["RATIOS"].split():
        t = time.time(); s = groups.solve(geo, .015, gas, ratio=float(x), rate=rate_d2, es=os.environ.get("COLD", "es") == "es", **kw)
        show("groups, ratio %s, cold %s" % (x, os.environ.get("COLD", "es")), s["fractions"], "balance %.4f, mean n %.4g T %.0f, %d groups, %d rounds, %.0f s, DSMC %s" % (s["balance"], np.average(s["n"], weights=s["mesh"].area), np.average(s["T"], weights=s["mesh"].area * s["n"]), len(s["groups"]), s["rounds"], time.time() - t, DSMC))
    sys.exit()
show("no collisions", dvm.solve(geo, .015, gas, rate=0, **kw, **wide)["fractions"])
show("BGK, D2", dvm.solve(geo, .015, gas, rate=rate_d2, **kw, **wide)["fractions"])
for pairs, pr, es in ((False, 2 / 3, False), (True, 1., False), (True, 2 / 3, False), (False, 2 / 3, True), (True, 2 / 3, True)):
    t = time.time(); s = hot.solve(geo, .015, gas, T_hot=T_hot, pairs=pairs, prandtl=pr, es=es, rate=rate_d2, **kw)
    show("%s (> %g K), cold %s" % ("two gases" if pairs else "hot part free", T_hot, "BGK" if pr == 1 else "ES-BGK" if es else "Shakhov"), s["fractions"], "hot in/out %.4f, balance %.4f, mean n %.4g T %.0f, %d rounds, %.0f s"
         % (s["hits"] / s["entering"], s["cold"]["balance"], np.average(s["n"], weights=s["mesh"].area), np.average(s["T"], weights=s["mesh"].area * s["n"]), s["rounds"], time.time() - t))
print("%-9s DSMC, tabulated cross section        pumped %s" % (case, DSMC))
