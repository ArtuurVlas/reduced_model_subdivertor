"""EIRENE with its collisions above the gates <-> collisions/dvm.py below them, repeated until the exchange stops changing.
EIRENE (case "loop_coll", FLIP=1): walls below the gates absorb D2 at its first hit. Taken from it: D2 made by D at every wall below (wldrm), D2 coming
down through the gates with its energy spectrum (wldnm, ewldm, run.log: coupling_spectrum.py), D2 it already sends up itself (-wldrm of the gates). The model turns the first two into all
that goes up; the difference goes back as strata 8, 9 with its strength and temperature. Gas at rest at T crosses with mean energy 2 kT.
  python3 coupling_iterate.py eirene <case> <iterations to leave out>   (matplotlib/3.10.9-gfbf-2026.1 SciPy-bundle/2026.05-gfbf-2026.1)
  python3 coupling_iterate.py model <case>                              (modules of the solver); writes <case>/return.txt for the next round
Environment COLLISIONS: eirene (default: the collisions of EIRENE itself), real (real D2) or none, for the gas below the gates (collisions/model.py).
INFLOW=measured: the D2 coming down with its measured place, direction and energy (case run with gate_trace.sh; gate_flow.py) instead of evenly and straight down,
with panels of 3 mm at the ends of the gates (GATE_MESH [m]), 15 mm elsewhere: that gas skims past the corners.
Whole loop: coupling_iterate.sh; with INFLOW=measured: gate_loop.sh"""
import glob, json, os, sys
from functools import partial
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); step, case = sys.argv[1], os.path.abspath(sys.argv[2])
run10 = os.path.exists(case + "/run10.txt")        # walls 812 K, pump = surface 103 with 5 % (RUN10, coupling_test_inputs.py)
walls = np.array([*range(39, 74), *range(75, 82), *range(89, 103), *([103] if run10 else [])]); gates = np.array([104, 105]); KT = 2 / 11604.518        # eV per K of 2 kT
if step == "eirene":
    first = int(sys.argv[3]); os.chdir(HERE); sys.argv = sys.argv[:1]
    exec(open("noise.py").read().split('K=["30"')[0])
    t = []
    for f in sorted(glob.glob(case + "/snap/fort.44.*"))[first:]:
        e = {k.replace(" ", ""): np.asarray(v, float) for k, v in read_eirene_data_fields(f).items() if k.startswith(("wld", "ewld"))}
        q = lambda n, i: sum(e[f"{n}({s})"][i - 1] for s in range(1, 10))
        t.append(np.concatenate([q("wldrm", walls), q("wldnm", gates), sum(e[f"wldnm({s})"][gates - 1] * e[f"ewldm({s})"][gates - 1] for s in range(1, 10)), -q("wldrm", gates),
                                 [e[f"wldnm({s})"][g - 1] for s in (8, 9) for g in gates]]))
    m, n = np.mean(t, 0), len(walls); a, b, c, d = m[:n], m[n:n + 2], m[n + 2:n + 4], m[n + 4:n + 6]
    json.dump(dict(made=a.tolist(), down=b.tolist(), T=(c / b / KT).tolist(), own=d.tolist(), energy=(c / b).tolist(), skip=-len(t), files=len(t)), open(case + "/exchange.json", "w"))
    print("EIRENE (%d iterations): D2 made below %.4g; down %s at %s K; straight up %s; down again of what was returned (strata 8, 9 x gates) %s" % (len(t), a.sum(), b.round(-17), (c / b / KT).round(), d.round(-17), m[n + 6:].round(-17)))
    sys.exit()
W = os.path.abspath(HERE + "/../../.."); sys.path[:0] = [W, HERE]
from collisions import model
import run10_plate
from coupling_spectrum import inflow, own_temperature, read
from collisions.coupling import SUBDIVERTOR, match, read_surfaces
from radiosity.geometry import load_geometry
d = json.load(open(case + "/exchange.json"))
x = float(open(case + "/rate.txt").read()) if os.path.exists(case + "/rate.txt") else 1.      # collision rate of this EIRENE run times x (RATE, coupling_test_inputs.py) = all flows times x here
S = read_surfaces("/data/leuven/380/vsc38070/solps-iter/runs/JT60SA_narrow_Donly/shielded_kn2p5_nocoll/eirene_add_surfaces.input.json", [*SUBDIVERTOR, *([103] if run10 else [])]); geo = load_geometry(W + "/geometries/jt60sa_subdivertor%s.toml" % ("_run10_gaps" * run10))
behind = [*range(55, 69)] if run10 else []            # walls behind the pump plate (run10_plate.py)
def released(p):
    q = match(p, {k: v for k, v in S.items() if k not in behind}, far=.03 if run10 else .003); out = np.zeros(len(q))
    if run10: q[np.isin(p["label"], ("pump", "gate_gap1", "gate_gap2"))] = 0; q[p["label"] == "pump"] = 103; assert all((q == i).any() for i in walls if i not in behind)
    for i, r in zip(walls, d["made"]):
        if i not in behind: out[q == i] = x * max(r, 0) / p["length"][q == i].sum()
    return out
edge = [S[i][1] - S[i][0] for i in gates]; down = [np.array([v[1], -v[0]]) / np.hypot(*v) for v in edge]; down = [n if n[1] < 0 else -n for n in down]        # normal towards the sub-divertor
parts, info = inflow(case + "/run.log", d["skip"], d["down"], d["energy"], [np.hypot(*v) for v in edge], down, own=d["own"]); gas = {g: [{**m, "n": x * m["n"]} for m in p] for g, p in zip(("gate1", "gate2"), parts)}
print("D2 coming down: hot share %s, energy share of it %s, T of the cold part %s K" % (*info.T[:2].round(3), info[:, 2].round()))
choice = os.environ.get("COLLISIONS", "eirene"); more = {}
if os.environ.get("INFLOW") == "measured":
    from gate_flow import arriving
    more["arriving"] = arriving(case, len(glob.glob(case + "/snap/fort.44.*")) + d["skip"], x)
ends = np.concatenate([S[i] for i in gates]); fine = float(os.environ.get("GATE_MESH", .003)); size = (lambda p: fine if np.hypot(*(ends - p).T).min() < 1e-6 else .015) if more else .015
solve = partial(run10_plate.solve, surfaces=S, behind={i: x * max(r, 0) for i, r in zip(walls, d["made"]) if i in behind}, T_wall=812., zeta_pump=.05) if run10 else model.solve
s = solve(geo, size, gas, collisions=choice, D=48, S=int(os.environ.get("S", 28)), released=released, tol=float(os.environ.get("TOL", 1e-6)), T_max=float(os.environ.get("T_MAX", 150000)), **more)
f = np.array(list(s["fractions"].values())); total = sum(d["made"]) + sum(d["down"]); up = f[1:] * total; own = np.array(d["own"])
E = np.array([float((g["flux"] * g["energy"]).sum() / g["flux"].sum() / 1.602177e-19) for g in s["gates"].values()])
spectra = read(case + "/run.log", d["skip"])[0]; Town = np.array([own_temperature(spectra, g, *x) for g, x in zip(gates, zip(d["down"], d["energy"], d["own"]))])
n, A = s["n"], s["mesh"].area; new = up - own; Tnew = (E * up - Town * KT * own) / new / KT; assert (new > 0).all() and np.isfinite(Tnew).all()
json.dump(dict(share=float(f[0]), pumped=float(f[0] * total), returned=new.tolist(), T=Tnew.tolist(), density=float(np.average(n, weights=A) / x)), open(case + "/model.json", "w"))
open(case + "/return.txt", "w").write("%.5e,%.5e,%.1f,%.1f" % (*new, *Tnew))
print("model (collisions: " + choice + "): per D2 made or coming down: pumped %.4f, up %.4f %.4f; pumped %.4g /s; energy going up %s eV; returned %s at %s K; straight up at %s K" % (*f, f[0] * total, E.round(4), new.round(-17), Tnew.round(), Town.round()))
print("   density below the gates %.3g /m3 (rate x %.4g); groups %s, their error %s" % (np.average(n, weights=A), x, s.get("ratio") or s.get("limits"), s.get("group_error")))
