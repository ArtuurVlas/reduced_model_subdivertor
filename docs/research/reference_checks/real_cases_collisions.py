"""How much do D2-D2 collisions change in the plasma runs? D2 made at the walls by D (fort.44) plus D2 coming down evenly through the gates at 900 K,
scaled so that the density without collisions is that of EIRENE (its split over the gates is not known without gate surfaces: 1 and 2 get the same density).
Fluxes per metre: EIRENE's are for the whole torus (NLTRA), divided by 2 pi R of the surface. Pump = surface 103 (ILIIN 1 in these runs), here the pump
wall 2 cm behind it. Walls 812 K, pump 5 %, gates open. Input /tmp/claude-2538070/real.json. Solver modules."""
import json, sys
from pathlib import Path
import numpy as np
W = str(Path(__file__).resolve().parents[3]); sys.path.insert(0, W)
from collisions import dvm
from collisions.coupling import match, read_surfaces
from radiosity.geometry import load_geometry
S = read_surfaces("/data/leuven/380/vsc38070/solps-iter/runs/JT60SA_narrow_Donly/shielded_kn2p5_nocoll/eirene_add_surfaces.input.json"); geo = load_geometry(W + "/geometries/jt60sa_subdivertor.toml"); mesh = None
for r, d in json.load(open("/tmp/claude-2538070/real.json")).items():
    def released(p):
        q = match(p, S); q[p["label"] == "pump"] = 103; out = np.zeros(len(q))
        for i, x in d["made"].items(): k = q == int(i); out[k] = x / max(p["length"][k].sum(), 1e-9)
        return out
    def run(rate, n):
        global mesh
        s = dvm.solve(geo, .02, {g: {"n": n, "T": 900.} for g in ("gate1", "gate2")}, rate=rate, zeta_pump=.05, D=32, S=12, mesh=mesh, accelerate=rate > 0, T_wall=812., released=released, tol=1e-5); mesh = s["mesh"]
        return s, np.average(s["n"], weights=mesh.area)
    n1 = run(0, 1e15)[1]; n2 = run(0, 1e19)[1]; n = max((d["n"] - n1) / (n2 - n1) * 1e19, 1e15); s0, m0 = run(0, n); s, m = run(dvm.RATE_EIRENE, n)
    f0, f = (np.array(list(x["fractions"].values())) * x["inflow"] for x in (s0, s)); made = sum(d["made"].values())
    L = mesh.panels["length"]; print("%-6s density: from the walls alone %.3g, EIRENE %.3g; hits on the pump per m: model %.3g, EIRENE %.3g" % (r, n1, d["n"], f0[0] / .05, d["pump_hits"]))
    print("%-6s Kn %.1f: D2 from the walls %.0f %% of the source | collisions change: pumped %+.1f %%, up gate 1 %+.1f %%, up gate 2 %+.1f %%, mean density %+.1f %%" % (r, 9e19 / d["n"], 100 * made / s["inflow"], *(100 * (f / f0 - 1)), 100 * (m / m0 - 1)), flush=True)
