"""Hot D2 mixed into the inflow of both gates: collisions/hot.py and dvm.py against particle simulation (audit_dsmc.c with the table cross_section.json), over density, hot share, temperature and shape.
Open gates (all that arrives leaves), walls 300 K, pump captures 0.3. Flux through a gate: 300 K gas with density 9e19 / Kn, of which a share (of the flux) is replaced by gas at rest at T.
Run from the root: python3 docs/research/reference_checks/hot_molecules/hot_dsmc.py <geometry> <mesh size [m]> <Kn> <T> <share> <molecules> <steps> [seed]
Environment SAVE=file.npz: keep the fields of the simulation (hot_fields.py compares models with them). GAS={"gate1": {"n":, "T":, "V": [x, y, z]}, ...}: this inflow instead of Kn, T and share, and ABSORB=0.5: share of the arriving molecules that leaves through a gate, the rest comes back at 300 K.
SIMONLY=1: only the simulation (for fine cells); the number of molecules is then set with a BGK solution on a 12 mm mesh."""
import ctypes, json, os, subprocess, sys, tempfile, time
from math import sqrt
import numpy as np
sys.path.insert(0, ".")
from collisions import dvm, hot
from collisions.gas import rate_d2
from radiosity.constants import K_B, M_D2
from radiosity.gatesource import complete_absorbance, inflow_per_length
from radiosity.geometry import load_geometry
from radiosity.mesh import build_mesh
from radiosity.solver import panel_zeta
name, h, Kn, T, share, NP, steps = sys.argv[1], *(float(x) for x in sys.argv[2:7]), int(sys.argv[7]); seed = int(sys.argv[8]) if len(sys.argv) > 8 else 1
HERE = "docs/research/reference_checks/"; geo = load_geometry("geometries/%s.toml" % name); P, nodes, tri, _ = build_mesh(geo, h); mesh = dvm.Mesh(nodes, tri, P, 24); lab, L, w = P["label"], P["length"], mesh.area
n = 9e19 / Kn; gas = {g: [{"n": n * (1 - share), "T": 300., "V": np.zeros(3)}, {"n": n * share * sqrt(300 / T), "T": T, "V": np.zeros(3)}] for g in ("gate1", "gate2")}
if "GAS" in os.environ: gas = {g: [{**v, "V": np.array(v.get("V", [0, 0, 0]), float)}] for g, v in json.loads(os.environ["GAS"]).items()}
ab_g = {g: float(os.environ["ABSORB"]) for g in gas} if "ABSORB" in os.environ else None; bc = dict(absorbance=ab_g, T_reflect={g: 300. for g in gas} if ab_g else None)
kw = dict(mesh=mesh, D=24, **bc); f = lambda s: np.array([*s["fractions"].values()]); t = time.time()
only = "SIMONLY" in os.environ
if only:
    r0 = dvm.solve(geo, .012, gas, rate=rate_d2, S=28, accelerate=True, D=24, **bc); n_mean = np.average(r0["n"], weights=r0["mesh"].area); print("BGK, D2 on 12 mm:", f(r0).round(4), flush=True)
res = {} if only else {"no collisions": dvm.solve(geo, h, gas, rate=0, S=28, **kw), "BGK, D2": dvm.solve(geo, h, gas, rate=rate_d2, S=28, accelerate=True, **kw), "two gases, Shakhov": hot.solve(geo, h, gas, prandtl=2 / 3, **kw), "two gases, BGK": hot.solve(geo, h, gas, **kw),
       "one gas, ES-BGK": dvm.solve(geo, h, gas, rate=rate_d2, S=28, accelerate=True, prandtl=2 / 3, es=True, **kw), "two gases, ES-BGK": hot.solve(geo, h, gas, prandtl=2 / 3, es=True, **kw)}; t1 = time.time() - t
tab = json.load(open(HERE + "hot_molecules/cross_section.json")); lg = np.linspace(np.log(20.), np.log(6e5), 500); g = np.exp(lg)
Kt = g * 1e-20 * np.exp(np.interp(np.log(.5 * M_D2 * g * g / hot.EV), np.log(tab["energy"]), np.log(tab["cross"])))
src = [(b, inflow_per_length(x, P["normal"][b]) * L[b], sqrt(2 * K_B * x["T"] / M_D2), x["V"]) for a, v in gas.items() for x in v for b in np.flatnonzero(lab == a)]
so = tempfile.mktemp(suffix=".so"); subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-shared", "-fPIC", HERE + "audit_dsmc.c", "-o", so, "-lm"], check=True); lib = ctypes.CDLL(so); lib.run.restype = ctypes.c_long
v0 = sqrt(2 * K_B * 300 / M_D2); zeta = panel_zeta(P, .3, complete_absorbance(P, ab_g, .3)); Wt = (n_mean if only else np.average(res["BGK, D2"]["n"], weights=w)) * w.sum() / NP; dt = .7 * h / v0 * min(1, 2 * Kn); skip = max(steps // 4, 1); nb = 10
pc = np.empty(mesh.B, np.int32); k, i = np.nonzero(mesh.nb < 0); pc[-1 - mesh.nb[k, i]] = k; ab, en, mom, info = np.zeros((nb, mesh.B)), np.zeros(mesh.B), np.zeros((mesh.K, 5)), np.zeros(3)
a = lambda x, t=float: np.ascontiguousarray(x, t); q = lambda x: x.ctypes.data_as(ctypes.c_void_p); l, c = ctypes.c_long, ctypes.c_double
A = [a(mesh.xy), a(mesh.tri, np.int32), a(mesh.nb, np.int32), a(w), a(P["p0"]), a(P["p1"]), a(P["normal"]), pc, a(zeta), np.full(mesh.B, v0), a([s[0] for s in src], np.int32), a([s[1] for s in src]), a([s[2] for s in src]), a([s[3] for s in src])]
B = [q(x) for x in A]; t = time.time()
N = lib.run(l(seed), l(steps), l(skip), c(dt), c(Wt), l(mesh.K), *B[:4], l(mesh.B), *B[4:10], l(len(src)), *B[10:14], c(1.), c(1.), c(1.), c(1.), l(nb), q(ab), q(en), q(mom), q(info), l(int(4 * NP)), l(len(lg)), c(lg[0]), c(lg[1] - lg[0]), q(a(Kt)))
if N < 0: sys.exit("too many molecules")
x = np.stack([ab[:, lab == o].sum(1) for o in ("pump", "gate1", "gate2")], 1); fr = x / x.sum(1)[:, None]; nn = mom[:, 0] * Wt / w / (steps - skip); TT = M_D2 / (3 * K_B) * (mom[:, 3] / mom[:, 0] - (mom[:, 1]**2 + mom[:, 2]**2) / mom[:, 0]**2)
print("%s %g mm, Kn %g, %g of the flux at %g K: DSMC %s +- %s, n %.4g T %.0f | out/in %.4f, %.0f per cell, %.0f + %.0f s" % (name, h * 1e3, Kn, share, T, fr.mean(0).round(4), (fr.std(0, ddof=1) / nb**.5).round(4), np.average(nn, weights=w), np.average(TT, weights=w * nn),
      x.sum() / (sum(s[1] for s in src) * dt / Wt * (steps - skip)), info[0] / mesh.K, t1, time.time() - t))
if "SAVE" in os.environ: np.savez(os.environ["SAVE"], n=nn, T=TT, u=np.stack([mom[:, 1] / mom[:, 0], mom[:, 2] / mom[:, 0]], 1), fractions=fr.mean(0), error=fr.std(0, ddof=1) / nb**.5, case=json.dumps(dict(name=name, h=h, Kn=Kn, T=T, share=share, **({"gas": json.loads(os.environ["GAS"])} if "GAS" in os.environ else {}), absorb=ab_g)), xy=mesh.xy, tri=mesh.tri)
for m, r in res.items(): print("   %-19s pumped %+5.1f %%  gates %+5.1f %+5.1f %%  density rms %4.1f %%  T %+5.0f K   %s" % (m, *(100 * (f(r) / fr.mean(0) - 1)), 100 * sqrt(np.average((r["n"] / nn - 1)**2, weights=w)), np.average(r["T"], weights=w * r["n"]) - np.average(TT, weights=w * nn), f(r).round(4)), flush=True)
