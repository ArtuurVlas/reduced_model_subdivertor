"""wall_dsmc.py with the approximations of collisions/groups.py switched on one by one (step_dsmc.c).
step_dsmc.py <case of cases.py> <mesh m> <molecules> <steps> <seed> <out.npz> <modes: rates inside products, e.g. 000 = exact pairs, 112 = the whole model of groups.py> <ratio, 0 = one gas> <time step factor>
WINDOW (environment): memory of the moments of the groups, in crossing times (0.5 m at 300 K); default an eighth of the run. Used: 2 to 4.
NMEAN (environment): expected mean density, saves a run of the solver."""
from cases import *
import ctypes, subprocess, tempfile
from collisions.gas import speed_rate, self_rate, _LG, _PAIR
from radiosity.constants import K_B, M_D2
from radiosity.gatesource import complete_absorbance, inflow_per_length, gate_temperatures
from radiosity.mesh import build_mesh
from radiosity.solver import panel_zeta
from radiosity.walls import panel_temperatures
case, h, NP, steps, seed, out, modes, ratio, DT = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6], [int(x) for x in sys.argv[7]], float(sys.argv[8]), float(sys.argv[9])
gas, kw = CASES[case]; gas = {g: [{**x, "V": np.array(x.get("V", (0, 0, 0)), float)} for x in (v if isinstance(v, list) else [v])] for g, v in gas.items()}
if "WCOLD" in os.environ: kw = {**kw, "T_wall": 300., "T_reflect": {g: 300. for g in half}}
geo = load_geometry(f"{W}/geometries/{J}.toml"); P, nodes, tri, _ = build_mesh(geo, h); mesh = dvm.Mesh(nodes, tri, P, 4); lab, L, w = P["label"], P["length"], mesh.area
if "NMEAN" in os.environ: n_mean = float(os.environ["NMEAN"])           # expected mean density: only sets how many molecules one particle stands for
else: s0, _ = run(case, h=.015, tol=1e-4) if "WCOLD" not in os.environ else (groups.solve(geo, .015, gas, D=24, **kw), 0); n_mean = np.average(s0["n"], weights=s0["mesh"].area)
absorb = complete_absorbance(P, kw.get("absorbance"), .3); TP = panel_temperatures(P, kw.get("T_wall", 300.), gate_temperatures(P, gas, absorb, kw.get("T_reflect")))[1]; TP = np.where(np.isfinite(TP), TP, 300.)
HERE = W + "/docs/research/reference_checks/"; lg = np.linspace(np.log(20.), np.log(6e5), 500); Kt = speed_rate(np.exp(lg))
src = [(b, inflow_per_length(x, P["normal"][b]) * L[b], sqrt(2 * K_B * x["T"] / M_D2), x["V"]) for a, v in gas.items() for x in v for b in np.flatnonzero(lab == a)]
so = tempfile.mktemp(suffix=".so"); subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-shared", "-fPIC", HERE + "hot_molecules/step_dsmc.c", "-o", so, "-lm"], check=True); lib = ctypes.CDLL(so); lib.run.restype = ctypes.c_long; os.remove(so)
v0 = sqrt(2 * K_B * 300 / M_D2); vh = sqrt(2 * K_B * TP.max() / M_D2); zeta = panel_zeta(P, .3, absorb); Wt = n_mean * w.sum() / NP
Kn = 9e19 / sum(x["n"] for x in gas["gate1"]); dt = DT * .7 * h / vh * min(1, 2 * Kn); skip = max(steps // 4, 1); nb = 80; cross = dt * v0 / .5
WINDOW = float(os.environ["WINDOW"]) / cross if "WINDOW" in os.environ else max(400., steps / 8)
pc = np.empty(mesh.B, np.int32); k, i = np.nonzero(mesh.nb < 0); pc[-1 - mesh.nb[k, i]] = k; ab, en, mom, info = np.zeros((nb, mesh.B)), np.zeros(mesh.B), np.zeros((mesh.K, 5)), np.zeros(6)
a = lambda x, t=float: np.ascontiguousarray(x, t); q = lambda x: x.ctypes.data_as(ctypes.c_void_p); l, c = ctypes.c_long, ctypes.c_double
A = [a(mesh.xy), a(mesh.tri, np.int32), a(mesh.nb, np.int32), a(w), a(P["p0"]), a(P["p1"]), a(P["normal"]), pc, a(zeta), a(np.sqrt(2 * K_B * TP / M_D2)), a([s[0] for s in src], np.int32), a([s[1] for s in src]), a([s[2] for s in src]), a([s[3] for s in src])]
B = [q(x) for x in A]; t = time.time()
T0 = TP.min(); hottest = max(x["T"] for v in gas.values() for x in v); NG = int(np.ceil(np.log(hottest / T0) / np.log(ratio))) + 2 if ratio and hottest > T0 * ratio**.5 else 1
lim = groups.limits_of(ratio, NG) if NG > 1 else np.array([1e30]); wid = groups.width(lim); mid = np.r_[1., lim * wid[1:]**.5][:NG] * T0 * K_B / M_D2
qg = [int(np.searchsorted(lim, x["T"] / T0, side="right")) for a_, v in gas.items() for x in v for b in np.flatnonzero(lab == a_)]; gn = np.zeros((mesh.K, NG))
lt = np.linspace(np.log(60.), np.log(1.5e5), 300); more = [a(lim), a(wid), a(mid), a(qg, np.int32), a(self_rate(np.exp(lt))), a(_PAIR)]
N = lib.run(l(seed), l(steps), l(skip), c(dt), c(Wt), l(mesh.K), *B[:4], l(mesh.B), *B[4:10], l(len(src)), *B[10:14], c(1.), c(1.), c(1.), c(1.), l(nb), q(ab), q(en), q(mom), q(info), l(int(4 * NP)), l(len(lg)), c(lg[0]), c(lg[1] - lg[0]), q(a(Kt)), l(NG), *[q(x) for x in more[:4]], *[l(m) for m in modes], c(WINDOW), l(len(lt)), c(lt[0] + np.log(K_B / M_D2)), c(lt[1] - lt[0]), q(more[4]), l(_PAIR.shape[0]), l(_PAIR.shape[1]), c(_LG[0]), c(_LG[1] - _LG[0]), q(more[5]), q(gn))
if N < 0: sys.exit("too many molecules")
every = np.stack([ab[:, lab == o].sum(1) for o in ("pump", "gate1", "gate2")], 1)          # of the whole run in 80 parts; the first quarter is start-up
x = every[nb // 4:].reshape(10, -1, 3).sum(1); fr = x / x.sum(1)[:, None]; nn = mom[:, 0] * Wt / w / (steps - skip); TT = M_D2 / (3 * K_B) * (mom[:, 3] / mom[:, 0] - (mom[:, 1]**2 + mom[:, 2]**2) / mom[:, 0]**2)
print("modes", sys.argv[7], "ratio %.3g dt x %g, cut %.4f |" % (ratio, DT, info[2]), case, "COLD" * ("WCOLD" in os.environ), "%g mm seed %d" % (h * 1e3, seed), "DSMC", fr.mean(0).round(5), "+-", (fr.std(0, ddof=1) / 10**.5).round(5), "n %.5g T %.1f" % (np.average(nn, weights=w), np.average(TT, weights=w * nn)), "out/in %.4f, %.0f per cell, %.0f s" % (x.sum() / (sum(s[1] for s in src) * dt / Wt * (steps - skip)), info[0] / mesh.K, time.time() - t), "steps in crossing times %.0f" % (steps * cross), "window %.1f, energy made: relaxation %+.2f %%, products %+.2f %% of the inflow; %.1f %% of the colliding energy in real collisions (fallback)" % (WINDOW * cross, 100 * info[3], 100 * info[4], 100 * info[5]), flush=True)
np.savez(out, n=nn, T=TT, f=fr.mean(0), e=fr.std(0, ddof=1) / 10**.5, every=every, cross=steps * cross, window=WINDOW * cross, w=w, groups=gn * Wt / w[:, None] / (steps - skip), xy=mesh.xy, tri=mesh.tri)
