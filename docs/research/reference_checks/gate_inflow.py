"""Our solver on the gas that goes in below the gates in a traced EIRENE run (gate_trace.sh; run10_balance.py first, for alone.json), as run10_same_input.py, with the D2 coming down
  even      evenly along the gate, cosine around straight down (as before)      measured  every molecule with its own place, direction and energy
and to see what matters:  place  measured place and energy, cosine direction      direction  measured direction and energy, even place      nolink  as measured, but energies dealt out anew: no link between energy and angle
half1, half2: every other molecule (noise). RULE=given|energy|beam: with real, another rule for who goes to which temperature group (real_inflow.py). RATIO=2: with real, these groups instead of chosen ones. Usage: gate_inflow.py <case> <none|eirene|real> <even|measured|...> ...     (env.sh)"""
import json, os, sys, time
from functools import partial
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.abspath(HERE + "/../../.."); sys.path[:0] = [W, HERE]
import run10_plate
from collisions.coupling import SUBDIVERTOR, match, read_surfaces
from coupling_spectrum import inflow
from gate_flow import arriving
from radiosity.geometry import load_geometry
case, choice = os.path.abspath(sys.argv[1]), sys.argv[2]; d = json.load(open(case + "/alone.json")); x = float(open(case + "/rate.txt").read()); x = 1. if x < 1e-6 else x; gates = (104, 105); behind = [*range(55, 69)]
S = read_surfaces("/data/leuven/380/vsc38070/solps-iter/runs/JT60SA_narrow_Donly/shielded_kn2p5_nocoll/eirene_add_surfaces.input.json", [*SUBDIVERTOR, 103]); geo = load_geometry(W + "/geometries/jt60sa_subdivertor_run10_gaps.toml")
def released(p):
    q = match(p, {k: v for k, v in S.items() if k not in behind}, far=.03); q[np.isin(p["label"], ("pump", "gate_gap1", "gate_gap2"))] = 103; out = np.zeros(len(q))
    for i, r in zip(d["walls"], d["made"]):
        if i in behind: continue
        k = q == i if i != 103 and (q == i).any() else p["label"] == "pump"; out[k] += x * max(r, 0) / p["length"][k].sum()
    return out
edge = [S[i][1] - S[i][0] for i in gates]; down = [np.array([v[1], -v[0]]) / np.hypot(*v) for v in edge]; down = [n if n[1] < 0 else -n for n in down]
parts, _ = inflow(case + "/run.log", d["skip"], d["down"], d["energy"], [np.hypot(*v) for v in edge], down, own=d["own"]); gas = {g: [{**m, "n": x * m["n"]} for m in p] for g, p in zip(("gate1", "gate2"), parts)}
files = len([f for f in os.listdir(case + "/snap") if f.startswith("fort.44")]); flow = arriving(case, files + d["skip"], x); rng = np.random.default_rng(5)
def variant(name):
    out = {}
    for g, i, n in zip(("gate1", "gate2"), gates, down):
        a = {k: v.copy() for k, v in flow[g].items()}; N = len(a["strength"]); speed = np.linalg.norm(a["velocity"], axis=1)
        if name == "direction": a["place"] = S[i][0] + rng.random(N)[:, None] * (S[i][1] - S[i][0])
        if name == "place":
            mu, phi = np.sqrt(rng.random(N)), 2 * np.pi * rng.random(N); t = np.sqrt(1 - mu**2); a["velocity"] = speed[:, None] * np.column_stack([mu * n[0] - t * np.cos(phi) * n[1], mu * n[1] + t * np.cos(phi) * n[0], t * np.sin(phi)])
        if name == "nolink":        # dealt out in proportion to the strength, so that the energy flux stays the same on average
            a["velocity"] *= (speed[rng.choice(N, N, p=a["strength"] / a["strength"].sum())] / speed)[:, None]
        if name.startswith("half"): a = {k: v[int(name[-1]) - 1::2] for k, v in a.items()}; a["strength"] *= flow[g]["strength"].sum() / a["strength"].sum()
        out[g] = a
    return out
fine = float(os.environ.get("GATE_MESH", 0)); ends = np.concatenate([S[i] for i in gates]); size = float(os.environ.get("MESH", .015))        # GATE_MESH: panels at the ends of the gates [m]
if fine: coarse = size; size = lambda p: fine if np.hypot(*(ends - p).T).min() < 1e-6 else coarse
print("%s: %d and %d molecules come down in %d passes" % (os.path.basename(case), *(len(a["strength"]) for a in flow.values()), -d["skip"]))
E = np.array(d["shares"]); print("%-10s pumped %.4f, up %.4f %.4f  +- %s | n %.3g T %.0f K" % ("EIRENE", *E, np.round(d["err"], 4), x * d["n"], d["T"]))
if "RULE" in os.environ: import real_inflow; from collisions import groups; groups.divide = real_inflow.rule(os.environ["RULE"], gas)
for name in sys.argv[3:]:
    t0 = time.time()
    s = run10_plate.solve(geo, size, gas, surfaces=S, behind={i: x * max(r, 0) for i, r in zip(d["walls"], d["made"]) if i in behind}, collisions=choice, D=int(os.environ.get("D", 48)), S=int(os.environ.get("S", 28)),
                          released=released, tol=float(os.environ.get("TOL", 1e-6)), T_wall=812., zeta_pump=.05, T_max=150000., **({} if name == "even" else {"arriving": variant(name)}), **({"ratio": float(os.environ["RATIO"])} if "RATIO" in os.environ else {}))
    A = s["mesh"].area; f = np.array([*s["fractions"].values()]); print("%-10s pumped %.4f, up %.4f %.4f | %+.1f %+.1f %+.1f %% | n %.3g T %.0f K | inflow / EIRENE %.5f, %d triangles, %.0f s" % (name, *f, *(100 * (f / E - 1)), np.average(s["n"], weights=A), np.average(s["T"], weights=A * s["n"]), s["inflow"] / x / d["source"], len(A), time.time() - t0), *(["groups %d, their error %.2g, energy up per D2 %s eV" % (len(s["groups"]), s.get("group_error", np.nan), np.round([(r["flux"] * r["energy"]).sum() / r["flux"].sum() / 1.602e-19 for r in s["gates"].values()], 4))] if "groups" in s else []), flush=True)
