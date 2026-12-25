"""How much of the difference between models and particle simulation is the gas, how much the model? The simulated gas (cross_section.json) has not exactly the viscosity and
hot-cold cross section the models use for D2. Here the models get those of the simulated gas; the DSMC values are read from the output of hot_dsmc.py.
Run from the root: python3 docs/research/reference_checks/hot_molecules/same_gas.py <output file of hot_dsmc.py>"""
import json, re, sys
import numpy as np
sys.path.insert(0, ".")
from collisions import dvm, hot
from collisions.gas import rate_d2
from radiosity.geometry import load_geometry
l = open(sys.argv[1]).read().split("\n")[0]; name = l.split()[0]; h, Kn, share, T = (float(x) for x in re.search(r" ([\d.]+) mm, Kn ([\d.]+), ([\d.]+) of the flux at ([\d.]+) K", l).groups())
ref = np.array([float(x) for x in re.search(r"DSMC \[(.*?)\]", l).group(1).split()]); geo = load_geometry("geometries/%s.toml" % name); h /= 1e3; n = 9e19 / Kn
gas = {g: [{"n": n * (1 - share), "T": 300.}, {"n": n * share * np.sqrt(300 / T), "T": T}] for g in ("gate1", "gate2")}
m = {"BGK": dict(), "Shakhov": dict(prandtl=2 / 3), "ES-BGK": dict(prandtl=2 / 3, es=True)}; mesh = None
def run(rate):
    global mesh; out = []
    for k in m.values():
        s = hot.solve(geo, h, gas, D=24, mesh=mesh, rate=rate, **k); mesh = s["mesh"]; out.append("%+5.1f" % (100 * (s["fractions"]["pumped"] / ref[0] - 1)))
    return " ".join(out)
a = run(rate_d2); tab = json.load(open("docs/research/reference_checks/hot_molecules/cross_section.json")); hot.ENERGY, hot.CROSS = np.array(tab["energy"]), 1e-20 * np.array(tab["cross"]); hot.self_rate = hot._self_rate()
print("%-18s Kn %-4g %4g %% at %5g K: pumped against DSMC [%%], %s: D2 as in the models %s | same gas as simulated %s | rate at 300 K %.3g, D2 %.3g" % (name, Kn, 100 * share, T, " ".join(m), a, run(hot.self_rate), hot.self_rate(300.), rate_d2(300.)), flush=True)
