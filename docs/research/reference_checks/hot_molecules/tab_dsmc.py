"""Which kinetic model is nearer to real collisions? DSMC (audit_dsmc.c: Bird's method, binary collisions) in the sub-divertor against the DG solver with BGK and Shakhov.
Molecule models: maxwell = the viscosity of EIRENE's BGK rate (k T / rate); vhs = viscosity of D2 (MU300 at 300 K, ~ T^OMEGA). Molecules without rotation.
Arguments: case (cold, hotwall, hotgas, below: input of coupling_below_gates.py, inflow at the temperature given as below:<T>), Kn (not used for below), model (free, maxwell, vhs),
mesh size [m], molecules (about), steps, seed, optional: "solver" to run the DG solver with collisions too, "dt=0.25" for a shorter time step (needed when hot molecules cross several cells per step)."""
import ctypes, json, subprocess, sys, time
from pathlib import Path
import numpy as np
W = str(Path(__file__).resolve().parents[3]); sys.path.insert(0, W)
from math import gamma, pi, sqrt
from radiosity.constants import K_B, M_D2
from radiosity.gatesource import complete_absorbance, inflow_per_length
from radiosity.geometry import load_geometry
from radiosity.solver import panel_zeta
from radiosity.mesh import build_mesh
from collisions import dvm
import os
MU300, OMEGA = float(os.environ.get("MU300",12.6e-6)), float(os.environ.get("OMEGA",.69))          # D2 [Pa s]
case, Kn, model, h, NP, steps, seed = sys.argv[1], float(sys.argv[2]), sys.argv[3], float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]); A = {"gate1": .5, "gate2": .5}; Tw = 812. if case == "hotwall" else 300.; zp = .3
geo = load_geometry(W + "/geometries/jt60sa_subdivertor.toml"); P, nodes, triangles, _ = build_mesh(geo, h); mesh = dvm.Mesh(nodes, triangles, P, 48); lab, L = P["label"], P["length"]; free = np.zeros(len(L)); Tr = {g: Tw for g in A}
if case.startswith("below"):                    # as coupling_below_gates.py: open gates, D2 released at the walls at 300 K, hot D2 down
    from collisions.coupling import match, read_surfaces
    d = json.load(open("/tmp/claude-2538070/review/loop_r2/exchange.json")); walls = np.array([*range(39, 74), *range(75, 82), *range(89, 103)]); S = read_surfaces("/data/leuven/380/vsc38070/solps-iter/runs/JT60SA_narrow_Donly/shielded_kn2p5_nocoll/eirene_add_surfaces.input.json"); q = match(P, S)
    for i, r in zip(walls, d["made"]): free[q == i] = max(r, 0) / L[q == i].sum()
    T = 2900. if case.endswith("spec") else float(case.split(":")[1]) if ":" in case else 2900.; A = Tr = None; gates = {g: [{"n": x / np.hypot(*(S[i][1] - S[i][0])) * 2 * sqrt(pi) / sqrt(2 * K_B * T / M_D2), "T": T, "V": (0., 0., 0.)}] for g, i, x in zip(("gate1", "gate2"), (104, 105), d["down"])}
    if case.endswith("spec"):
        sys.path.insert(0, str(Path(__file__).parent)); from coupling_spectrum import inflow
        v = [S[i][1] - S[i][0] for i in (104, 105)]; nn = [np.array([x[1], -x[0]]) / np.hypot(*x) for x in v]; nn = [x if x[1] < 0 else -x for x in nn]
        pp, info_ = inflow("/tmp/claude-2538070/review/loop_r2/run.log", d["skip"], d["down"], d["energy"], [np.hypot(*x) for x in v], nn, own=d["own"]); print("hot share", info_.round(3).tolist())
        gates = {g: [{**y, "V": tuple(np.asarray(y.get("V", (0., 0., 0.)), float))} for y in p_] for g, p_ in zip(("gate1", "gate2"), pp)}
else:
    n = 9e19 / Kn; gates = {k: [{"n": n, "T": 300., "V": (0., 0., 0.)}] for k in A}
    if case == "hotgas": gates = {"gate1": [{"n": n, "T": 1500., "V": (-500., -500., 0.)}], "gate2": [{"n": n, "T": 1000., "V": (300., -500., 0.)}]}
hot = max(x["T"] + M_D2 * np.dot(x["V"], x["V"]) / (3 * K_B) for v in gates.values() for x in v); zeta = panel_zeta(P, zp, complete_absorbance(P, A, zp))
if case == "equil": zeta = np.where(np.isin(lab, ["gate1", "gate2"]), 1., 0.)
src = [(b, inflow_per_length({**x, "V": np.array(x["V"])}, P["normal"][b]) * L[b], sqrt(2 * K_B * x["T"] / M_D2), x["V"]) for g, v in gates.items() for x in v for b in np.flatnonzero(lab == g)] + [(b, free[b] * L[b], sqrt(2 * K_B * Tw / M_D2), (0., 0., 0.)) for b in np.flatnonzero(free > 0)]
qp, qr, qv, qd = np.array([s[0] for s in src], np.int32), np.array([s[1] for s in src]), np.array([s[2] for s in src]), np.array([s[3] for s in src], float); tot = qr.sum()
kw = dict(absorbance=A, D=48, S=20, mesh=mesh, T_wall=Tw, T_reflect=Tr, tol=1e-6, T_max=min(max(hot, 1000.),60000.), released=free if case.startswith("below") else None); f = lambda s: np.array([float(x) for x in s["fractions"].values()])
s = dvm.solve(geo, h, gates, rate=0, **kw); ref = {"no collisions": s}
if "solver" in sys.argv[8:]:
    for nm, r, pr in (("BGK", 1, 1.), ("Shakhov", 1, 2 / 3), ("BGK, rate x 2/3", 2 / 3, 1.)): ref[nm] = dvm.solve(geo, h, gates, rate=r * dvm.RATE_EIRENE, accelerate=True, prandtl=pr, **kw)
for nm, x in ref.items(): print("%-8s Kn %g DG   %-16s %s  mean n %.4g T %.1f" % (case, Kn, nm, f(x).round(4), np.average(x["n"], weights=mesh.area), np.average(x["T"], weights=mesh.area * x["n"])), flush=True)
p = 0. if model != "vhs" else 2 - 2 * OMEGA; g0 = 2 * sqrt(K_B * 300 / M_D2); K0 = 0. if model == "free" else 2 * dvm.RATE_EIRENE if model == "maxwell" else 5 * K_B * 300 / (8 * MU300) * 3 * sqrt(pi) / (.5 * gamma((7 + p) / 2))
so = "/tmp/claude-2538070/review/b10/so/dsmc_%d.so" % seed; subprocess.run(["gcc", "-O3", *(["-DPHELPS"] if os.environ.get("PH") else []), "-march=native", "-ffast-math", "-shared", "-fPIC", str(Path(__file__).with_name("tab_dsmc.c")), "-o", so, "-lm"], check=True); lib = ctypes.CDLL(so); lib.run.restype = ctypes.c_long
Wt = np.average(s["n"], weights=mesh.area) * mesh.area.sum() / NP; dt = next((float(q[3:]) for q in sys.argv[8:] if q[:3] == "dt="), 1.) * .7 * h / sqrt(2 * K_B * Tw / M_D2); pc = np.empty(mesh.B, np.int32); k, i = np.nonzero(mesh.nb < 0); pc[-1 - mesh.nb[k, i]] = k; vw = np.full(mesh.B, sqrt(2 * K_B * Tw / M_D2))
nb_ = 10; ab, en, mom, info = np.zeros((nb_, mesh.B)), np.zeros(mesh.B), np.zeros((mesh.K, 5)), np.zeros(3); a_ = lambda x, t=float: np.ascontiguousarray(x, t); hold = [a_(mesh.xy), a_(mesh.tri, np.int32), a_(mesh.nb, np.int32), a_(mesh.area), a_(P["p0"]), a_(P["p1"]), a_(P["normal"]), pc, a_(zeta), vw, qp, qr, qv, a_(qd)]; q_ = [x.ctypes.data_as(ctypes.c_void_p) for x in hold]; l, c = ctypes.c_long, ctypes.c_double; skip = steps // 4; t = time.time()
N = lib.run(l(seed), l(steps), l(skip), c(dt), c(Wt), l(mesh.K), *q_[:4], l(mesh.B), *q_[4:10], l(len(qp)), *q_[10:14], c(K0), c(g0), c(p), c(8 * sqrt(2 * K_B * hot / M_D2)), l(nb_), *[x.ctypes.data_as(ctypes.c_void_p) for x in (ab, en, mom, info)], l(int(6 * NP)))
if N < 0: sys.exit("too many molecules")
x = np.stack([ab[:, lab == g].sum(1) for g in ("pump", "gate1", "gate2")], 1); fr = x / x.sum(1)[:, None]; inj = tot * dt / Wt * (steps - skip); PAIRS = info[1] / (steps * dt) * Wt; print("pairs/s per m %.5g, expected n^2/2 K0 <(g/g0)^p> area %.5g" % (PAIRS, .5 * (9e19 / Kn)**2 * mesh.area.sum() * K0 * gamma((3 + p) / 2) / gamma(1.5))) if case == "equil" else None; nn = mom[:, 0] * Wt / mesh.area / (steps - skip); vv = mom[:, 3] / mom[:, 0] - (mom[:, 1]**2 + mom[:, 2]**2) / mom[:, 0]**2; TT = M_D2 * vv / (3 * K_B); w = mesh.area
print("%-8s Kn %g DSMC %-16s %s +- %s  mean n %.4g T %.1f | out/in %.4f, %.3g molecules, %.0f per cell, clipped %g, %.0f s" % (case, Kn, model, fr.mean(0).round(4), (fr.std(0, ddof=1) / nb_**.5).round(4), np.average(nn, weights=w), np.average(TT, weights=w * nn), x.sum() / inj, info[0], info[0] / mesh.K, info[2], time.time() - t), flush=True)
for nm, r in ref.items():
    d = r["n"] / nn - 1; print("   fields, %-16s against DSMC: n mean %+.2f %% rms %.2f %%, T mean %+.1f K rms %.1f K" % (nm, 100 * np.average(d, weights=w), 100 * np.average(d**2, weights=w)**.5, np.average(r["T"] - TT, weights=w), np.average((r["T"] - TT)**2, weights=w)**.5))
