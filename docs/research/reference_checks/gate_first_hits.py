"""Free flight below the gates of a traced run without collisions (gate_trace.sh, B_none), with exact rays instead of our solver: every D2 that comes down flies straight to its first wall, after that view factors.
Compared with EIRENE per surface: all D2 that arrives (wldnm). Shows whether a difference comes from the inflow, our solver, or what happens at and behind the walls. Usage: gate_first_hits.py <case> <passes to leave out>   (env.sh)"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.abspath(HERE + "/../../.."); sys.path[:0] = [W, HERE]
from collisions.coupling import SUBDIVERTOR, match, read_surfaces
from gate_flow import arriving, crossings
from radiosity.geometry import load_geometry
from radiosity.solver import run_model
case, skip = os.path.abspath(sys.argv[1]), int(sys.argv[2]); R = "/data/leuven/380/vsc38070/solps-iter/runs/JT60SA_narrow_Donly/"
S = read_surfaces(R + "shielded_kn2p5_nocoll/eirene_add_surfaces.input.json", [*SUBDIVERTOR, 103]); pocket = [*range(55, 69)]
m = run_model(.007, .05, {g: [{"n": 1e19, "T": 300., "V": np.zeros(3)}] for g in ("gate1", "gate2")}, geometry=load_geometry(W + "/geometries/jt60sa_subdivertor_run10.toml")); P, F, L, z = m["panels"], m["F"], m["panels"]["length"], m["zeta"]; lab = P["label"]
q = match(P, {k: v for k, v in S.items() if k not in pocket}, far=.03); q[lab == "pump"] = 103; mid = (P["p0"] + P["p1"]) / 2
gap = (lab == "wall") & ((np.hypot(*(mid - [2.1318, -2.7398]).T) < .006) | ((mid[:, 0] > 2.354) & (mid[:, 0] < 2.365) & (mid[:, 1] < -2.965)))
tal = crossings(case, skip)[2]; t = lambda n: np.mean([x[n] for x in tal], 0); hit, out, D = t("wldnm(0)"), t("wldrm(0)"), t("wldna(0)") - t("wldra(0)")
free = np.zeros(len(L)); walls = sorted(set(S) - {104, 105})
for i in walls:
    k = gap if i in pocket else q == i; v = max(D[i - 1], 0) / 2 * (.95 if i == 103 else 1); free[k] += v * L[k] / L[k].sum()      # D that ends on the pump: 5 % of it is pumped
first = np.zeros(len(L)); p0, e = P["p0"], P["p1"] - P["p0"]
for g, a in arriving(case, skip).items():
    for i in range(0, len(a["strength"]), 4000):
        x, d, w = a["place"][i:i + 4000, None], a["velocity"][i:i + 4000, None, :2], a["strength"][i:i + 4000]
        det = d[..., 0] * -e[:, 1] + d[..., 1] * e[:, 0]; r = p0 - x
        with np.errstate(all="ignore"): s = (r[..., 0] * -e[:, 1] + r[..., 1] * e[:, 0]) / det; u = (d[..., 0] * r[..., 1] - d[..., 1] * r[..., 0]) / det
        s = np.where((u >= -1e-9) & (u <= 1 + 1e-9) & (s > 0), s, np.inf); s[:, lab == g] = np.inf; j = s.argmin(1); lost = ~np.isfinite(s.min(1)); j[lost] = np.flatnonzero(lab == g)[0]
        first += np.bincount(j, w, len(L))
total = np.linalg.solve(np.eye(len(L)) - F.T * (1 - z), first + F.T @ free); source = free.sum() + first.sum()
print("shares: pumped %.4f, up %.4f %.4f; EIRENE %.4f %.4f %.4f" % (*[(total * (z if o == "pump" else 1.))[lab == o].sum() / source for o in ("pump", "gate1", "gate2")], *(np.array([hit[102] * .05, -out[103], -out[104]]) / (hit[102] * .05 - out[103] - out[104]))))
print("surface: arriving in EIRENE, here [% of the source], here / EIRENE; first hits [%]; D2 made there [%]")
for i in [*(k for k in walls if k not in pocket)]:
    k = q == i
    if hit[i - 1] > 0: print("%4d  %7.2f %7.2f  %.3f   %6.2f  %6.2f" % (i, 100 * hit[i - 1] / source, 100 * total[k].sum() / source, total[k].sum() / hit[i - 1], 100 * first[k].sum() / source, 100 * free[k].sum() / source))
