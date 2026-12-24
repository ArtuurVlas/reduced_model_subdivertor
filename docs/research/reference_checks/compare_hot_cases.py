"""EIRENE cases against the DG solver: fractions (mean over the iterations after the first 15), mean density and temperature of the gas.
Two steps, as the readers and the solver need different modules:
  python3 compare_hot_cases.py eirene <case> ...   (matplotlib/3.10.9-gfbf-2026.1 SciPy-bundle/2026.05-gfbf-2026.1)
  python3 compare_hot_cases.py model               (modules of the solver)"""
import json, os, re, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = "/tmp/claude-2538070/hot_cases.json"
if sys.argv[1] == "eirene":
    os.chdir(HERE); names = sys.argv[2:]; sys.argv = sys.argv[:1]
    exec(open("noise.py").read().split('K=["30"')[0])
    res = {}
    for c in names:
        its = []
        for block in re.findall(r"NO\. SPECIES  PUMPED FLUX\n(.*?)PUMPED FLUX \(ATOMIC\) PER SPECIES", open(R + c + "/run.log").read(), re.S):
            f = {int(a): float(b) for a, b in re.findall(r"^\s*(\d+)\s+D2\s+(\S+)", block, re.M)}
            if 104 in f: its.append([sum(v for k, v in f.items() if k < 100) / sum(f.values()), f[104] / sum(f.values()), f[105] / sum(f.values())])
        l = load(c); x = np.array(its)[15:] if len(its) > 30 else np.array([[l["fr"]["pumped_fraction"], *l["fr"]["leaving_fraction"].values()]] * 2); w = l["area"] * l["ntot"]
        res[c] = dict(fractions=x.mean(0).tolist(), error=(x.std(0, ddof=1) / len(x)**.5).tolist(), last_run=[l["fr"]["pumped_fraction"], *l["fr"]["leaving_fraction"].values()], balance=l["fr"]["balance"], iterations=len(its),
                      n=float(np.average(l["ntot"], weights=l["area"])), T=float(np.average(l["T"], weights=w)))
        print(c, {k: np.round(v, 5).tolist() if k != "n" else "%.4g" % v for k, v in res[c].items()})
    json.dump(res, open(OUT, "w"))
else:
    sys.path.insert(0, os.path.abspath(HERE + "/../../.."))
    from radiosity.geometry import load_geometry
    from collisions import dvm
    geo = load_geometry(sys.path[0] + "/geometries/jt60sa_subdivertor.toml"); A = {"gate1": .5, "gate2": .5}; m = None; n = 3.6e19
    hot = {"gate1": {"n": n, "T": 1500., "V": (-500., -500., 0.)}, "gate2": {"n": n, "T": 1000., "V": (300., -500., 0.)}}; cold = {g: {"n": n, "T": 300.} for g in A}
    for c, e in json.load(open(OUT)).items():
        Tw = 812. if "hotwall" in c else 300.
        s = dvm.solve(geo, .01, hot if "hotgas" in c else cold, rate=dvm.RATE_EIRENE if "nocoll" not in c else 0, absorbance=A, T_wall=Tw, T_reflect={g: Tw for g in A}, D=48, S=16, mesh=m, accelerate="nocoll" not in c, tol=1e-5)
        m = s["mesh"]; f = np.array(list(s["fractions"].values())); w = m.area
        print("%-28s EIRENE %s +- %.5f (%d iterations) | model %s | difference %s" % (c, np.round(e["fractions"], 4), max(e["error"]), e["iterations"], f.round(4), (f - e["fractions"]).round(4)))
        print("%-28s mean n %.4g / %.4g (%+.1f %%), mean T by mass %.0f / %.0f K (%+.1f %%)" % ("", e["n"], np.average(s["n"], weights=w), 100 * (np.average(s["n"], weights=w) / e["n"] - 1), e["T"], np.average(s["T"], weights=w * s["n"]), 100 * (np.average(s["T"], weights=w * s["n"]) / e["T"] - 1)))
