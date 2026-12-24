"""First hits known per EIRENE surface: error of pumped and returned fractions against the full view factor model."""
import sys
from pathlib import Path
import numpy as np
W = str(Path(__file__).resolve().parents[3]); sys.path.insert(0, W)
from collisions.coupling import exit_table, match, read_surfaces, returned
from radiosity.geometry import load_geometry
from radiosity.solver import run_model
geo = load_geometry(W + "/geometries/jt60sa_subdivertor.toml"); A = {"gate1": .5, "gate2": .5}
S = read_surfaces("/data/leuven/380/vsc38070/solps-iter/runs/JT60SA_narrow_Donly/shielded_kn2p5_coll/eirene_add_surfaces.input.json")
M = lambda n, T, *V: [{"n": n, "T": T, "V": np.array([*V, 0.])}]
none = [{"n": 0., "T": 300., "V": np.zeros(3)}]
cases = {"cold": {"gate1": M(1e19, 300., 0, 0), "gate2": M(1e19, 300., 0, 0)}, "hot, drifting": {"gate1": M(1e19, 1500., -500, -500), "gate2": M(1e19, 1000., 300, -500)},
         "gate 1 only": {"gate1": M(1e19, 300., 0, 0), "gate2": []}, "gate 2 only": {"gate1": [], "gate2": M(1e19, 300., 0, 0)}, "strong drift": {"gate1": M(1e19, 1000., -2000, -1000), "gate2": M(1e19, 1000., 1000, -2000)}}
for name, g in cases.items():
    m = run_model(.007, .3, g, geometry=geo, absorbance=A, T_reflect={x: 300. for x in A}); k = match(m["panels"], S)
    o, T = exit_table(m, k); hits = {int(i): m["Y"][k == i].sum() for i in np.unique(k)}; tot = m["Y"].sum()
    full = np.array([m["pumped_fraction"], *(m["leaving_fraction"][x] for x in A)]); r = returned(T, hits) / tot
    print("%-14s %d surfaces, view factor model" % (name, len(hits)), full.round(5), "table", r.round(5), "difference", (r - full).round(5), flush=True)
