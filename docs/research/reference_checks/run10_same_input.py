"""Our solver on the gas that goes in below the gates in EIRENE alone (alone.json of run10_balance.py, spectra in run.log), walls and pump of run10: no loop, so what differs is
the solver and the hand-over at the gates. CLOSED=1: the gaps beside the pump plate closed by walls, as before run10_plate.py. Usage: run10_same_input.py <case> <none|eirene|real> ...   (modules of the solver)"""
import json, os, sys
from functools import partial
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.abspath(HERE + "/../../.."); sys.path[:0] = [W, HERE]
from collisions import model
import run10_plate
from collisions.coupling import SUBDIVERTOR, match, read_surfaces
from coupling_spectrum import inflow
from radiosity.geometry import load_geometry
case = os.path.abspath(sys.argv[1]); d = json.load(open(case + "/alone.json")); x = float(open(case + "/rate.txt").read()); x = 1. if x < 1e-6 else x; gates = (104, 105); closed = "CLOSED" in os.environ; behind = [*range(55, 68 if closed else 69)]; K = 11604.518
S = read_surfaces("/data/leuven/380/vsc38070/solps-iter/runs/JT60SA_narrow_Donly/shielded_kn2p5_nocoll/eirene_add_surfaces.input.json", [*SUBDIVERTOR, 103]); geo = load_geometry(W + "/geometries/jt60sa_subdivertor_run10%s.toml" % ("" if closed else "_gaps"))
def released(p):
    q = match(p, {k: v for k, v in S.items() if k not in behind}, far=.03); q[np.isin(p["label"], ("pump", "gate_gap1", "gate_gap2"))] = 103; out = np.zeros(len(q))
    for i, r in zip(d["walls"], d["made"]):
        if i in behind and not closed: continue
        k = q == i if i != 103 and (q == i).any() else p["label"] == "pump"; out[k] += x * max(r, 0) / p["length"][k].sum()
    return out
edge = [S[i][1] - S[i][0] for i in gates]; down = [np.array([v[1], -v[0]]) / np.hypot(*v) for v in edge]; down = [n if n[1] < 0 else -n for n in down]
parts, _ = inflow(case + "/run.log", d["skip"], d["down"], d["energy"], [np.hypot(*v) for v in edge], down, own=d["own"]); gas = {g: [{**m, "n": x * m["n"]} for m in p] for g, p in zip(("gate1", "gate2"), parts)}
print("%-10s pumped %.4f, up %.4f %.4f | n %.3g T %.0f K" % ("EIRENE", *d["shares"], x * d["n"], d["T"]))
for c in sys.argv[2:]:
    s = (model.solve if closed else partial(run10_plate.solve, surfaces=S, behind={i: x * max(r, 0) for i, r in zip(d['walls'], d['made']) if i in behind}))(geo, .015, gas, collisions=c, D=48, S=28, released=released, tol=1e-6, T_wall=812., zeta_pump=.05, T_max=150000.); A = s["mesh"].area
    print("%-10s pumped %.4f, up %.4f %.4f | n %.3g T %.0f K" % (c, *s["fractions"].values(), np.average(s["n"], weights=A), np.average(s["T"], weights=A * s["n"])), flush=True)
