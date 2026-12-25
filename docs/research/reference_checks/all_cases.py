"""The basic model on every EIRENE case of the isolated sub-divertor: error, time, and where the time goes. The same settings for every case, nothing chosen per case.
Every case is solved from scratch on one core. First audit_extract.py. Usage: OMP_NUM_THREADS=1 python3 all_cases.py <model> <mesh size [m]> <directions over half a turn> <speeds> [out.json]
Models: viewfactors (no collisions at all), fluid (collisions/fluid.py: isothermal, 300 K only), and with collisions/dvm.py bgk_eirene (EIRENE's collision rate), bgk_d2, shakhov, es (all three: viscosity of real D2), and groups (collisions/groups.py).
Without collisions the last four are the same: only bgk_eirene does those cases. The two-gas model (collisions/hot.py) equals es here: no case has inflow above its limit of 2000 K."""
import json, sys, time
from pathlib import Path
import numpy as np
W = str(Path(__file__).resolve().parents[3]); sys.path.insert(0, W)
from radiosity.geometry import load_geometry
from radiosity.mesh import build_mesh
from radiosity.moments import moments
from radiosity.solver import run_model
from collisions import dvm, fluid, groups, synthetic
from collisions.gas import rate_d2
import matplotlib.tri as mt
E = np.load("/tmp/claude-2538070/audit/eirene_fields.npz"); model, h, D, S = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); geo = load_geometry(W + "/geometries/jt60sa_subdivertor.toml"); A = {"gate1": .5, "gate2": .5}
LEAVE = {"30": 10, "10": 10, "5": 10, "2p5": 10, "1": 20, "0p5": 40, "hotwall": 10, "hotgas": 35}        # iterations before EIRENE's collision background has settled
clock = {"sweep": 0., "fluid": 0.}; calls = {"sweep": 0, "fluid": 0}
def timed(cls, name, key):
    f = getattr(cls, name)
    def g(*a, **k):
        t = time.perf_counter(); r = f(*a, **k); clock[key] += time.perf_counter() - t; calls[key] += 1; return r
    setattr(cls, name, g)
timed(dvm.Mesh, "sweep", "sweep"); timed(synthetic.Accelerator, "update", "fluid"); timed(synthetic.Accelerator, "__call__", "fluid")
t = time.perf_counter(); P, nodes, tr, _ = build_mesh(geo, h); t_gmsh = time.perf_counter() - t; t = time.perf_counter(); mesh = dvm.Mesh(nodes, tr, P, D); t_order = time.perf_counter() - t
KIND = {"bgk_eirene": dict(rate=dvm.RATE_EIRENE), "bgk_d2": dict(rate=rate_d2), "shakhov": dict(rate=rate_d2, prandtl=2 / 3), "es": dict(rate=rate_d2, prandtl=2 / 3, es=True), "groups": {}}
print(model, "| mesh %g mm: %d triangles, %d panels, %d directions, %d speeds | gmsh %.2f s, sweep order %.2f s (once per geometry)" % (h * 1e3, mesh.K, mesh.B, 2 * D, S, t_gmsh, t_order))
tri, area = E["tri"], .5 * abs(np.cross(E["tri"][:, 1] - E["tri"][:, 0], E["tri"][:, 2] - E["tri"][:, 0]))
k = 6; l = np.array([(i + 1 / 3, j + 1 / 3) for i in range(k) for j in range(k - i)] + [(i + 2 / 3, j + 2 / 3) for i in range(k - 1) for j in range(k - 1 - i)]) / k; l = np.c_[1 - l.sum(1), l]
q = np.einsum("qk,ckx->cqx", l, tri).reshape(-1, 2); find = mt.Triangulation(*mesh.xy.T, mesh.tri).get_trifinder()(*q.T).reshape(len(tri), -1); good = (E["share"] > .998) & (find >= 0).all(1); w = area[good]
rms = lambda x: np.average(x**2, weights=w)**.5; out = {}
print("%-8s | %-26s | %-26s | error pumped, gate 1, gate 2 [%%]| density mean  rms | T rms | time [s]  sweeps  fluid  rest | flights" % ("case", "EIRENE pumped gate1 gate2", "model"))
NO, YES = ["30n", "10n", "5n", "2p5n", "1n", "0p5n", "0p1n"], ["30", "10", "5", "2p5", "1", "0p5", "hotwall", "hotgas"]
c0 = dvm.M_D2 / (3 * dvm.K_B)
for case in {"viewfactors": NO + YES, "bgk_eirene": NO + YES, "fluid": YES[:6]}.get(model, YES):
    free = case.endswith("n"); kn = "2p5" if case.startswith("hot") else case.rstrip("n"); n0 = 9e19 / float(kn.replace("p", ".")); Tw = 812. if case == "hotwall" else 300.
    name = "shielded_kn%s_nocoll" % kn if free else "shielded_kn2p5_coll_" + case if case.startswith("hot") else "shielded_kn%s_coll" % kn
    g = {a: {"n": n0, "T": 300.} for a in A} if case != "hotgas" else {"gate1": {"n": n0, "T": 1500., "V": (-500., -500., 0.)}, "gate2": {"n": n0, "T": 1000., "V": (300., -500., 0.)}}
    for x in (clock, calls): x.update(sweep=0, fluid=0)
    refl = {a: Tw for a in A}; m = lambda x: x[find].mean(1)[good]; note = ""; t = time.perf_counter()
    try:
        if model == "viewfactors":
            r = run_model(h, .3, {a: [{**v, "V": np.array(v.get("V", (0., 0., 0.)))}] for a, v in g.items()}, Tw, geo, A, refl); t = time.perf_counter() - t; f = np.array([r["pumped_fraction"], *r["leaving_fraction"].values()])
            z = moments(mesh.xy[mesh.tri].mean(1), r); n, T, u = z["n"], z["T"], np.stack([z["ux"], z["uy"]], 1) if "ux" in z else np.asarray(z["u"])[:, :2]
        elif model == "fluid":
            for relax, o in ((1., 60), (.5, 120), (.2, 200)):
                try: r = fluid.solve(geo, h, g, absorbance=A, relax=relax, outer=o); break
                except RuntimeError as x: r, why = None, str(x)
            if r is None: raise RuntimeError(why)
            t = r["time"]; f = np.array([*r["fractions"].values()]); n, u, T = r["n"], r["u"], 0 * r["n"] + 300.; assert len(n) == mesh.K; note = "relax %g, %d rounds, change left %.0e" % (relax, len(r["history"]), r["history"][-1])
        elif model == "groups":
            s = groups.solve(geo, h, g, absorbance=A, D=D, S=S, mesh=mesh, T_wall=Tw, T_reflect=refl, tol=1e-5); t = time.perf_counter() - t
            f = np.array([float(x) for x in s["fractions"].values()]); n, u, T = s["n"], s["u"], s["T"]; note = "%d groups, %d rounds, %d passes" % (len(s["groups"]), s["rounds"], s.get("passes", 0))
        else:
            s = dvm.solve(geo, h, g, **({"rate": 0} if free else KIND[model]), absorbance=A, D=D, S=S, mesh=mesh, accelerate=not free, T_wall=Tw, T_reflect=refl, tol=1e-5); t = time.perf_counter() - t
            f = np.array([float(x) for x in s["fractions"].values()]); n, u, T = s["n"], s["u"], s["T"]
    except RuntimeError as x:
        out[case] = dict(failed=str(x)); print("%-8s no solution: %s" % (case, x), flush=True); continue
    e = E["last_" + name] if free else E["its_" + name][LEAVE[case]:].mean(0); x = E["its_" + name][LEAVE[case]:] if not free else None
    nn = m(n); uu = np.stack([m(n * u[:, i]) / nn for i in (0, 1)], 1); TT = m(n * (T + c0 * (u**2).sum(1))) / nn - c0 * (uu**2).sum(1)
    dn = 100 * (nn / E["n_" + name][good] - 1); dT = 100 * (TT / E["T_" + name][good] - 1); err = 100 * (f / e - 1)
    o = out[case] = dict(eirene=e.tolist(), model=f.tolist(), error=err.tolist(), n_mean=float(np.average(dn, weights=w)), n_rms=float(rms(dn)), T_rms=float(rms(dT)), time=t, sweep=clock["sweep"], fluid=clock["fluid"], flights=calls["sweep"],
                         fluid_calls=calls["fluid"], scatter=None if free else (x.std(0, ddof=1) / e * 100).tolist(), averaged=None if free else len(x), iterations=len(E["its_" + name]), note=note)
    print("%-8s | %.4f %.4f %.4f             | %.4f %.4f %.4f       | %+6.2f %+6.2f %+6.2f        | %+6.2f %5.2f | %5.2f | %6.2f  %5.2f  %5.2f  %5.2f | %d %s" % (case, *e, *f, *err, o["n_mean"], o["n_rms"], o["T_rms"], t, o["sweep"], o["fluid"], t - o["sweep"] - o["fluid"], o["flights"], note), flush=True)
if len(sys.argv) > 5: json.dump(dict(model=model, mesh=[mesh.K, mesh.B, h, D, S, t_gmsh, t_order], cases=out), open(sys.argv[5], "w"), indent=1)
