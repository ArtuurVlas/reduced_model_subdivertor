"""run10 with frozen plasma (real_case_inputs.py): EIRENE against our solver, D2 only. The solver gets what EIRENE measured: D2 made at every wall by D, and D2 coming down
through the gates with its energy spectrum. Pump: surface 103, 5 %. Walls 812 K. EIRENE is a torus, the solver a straight channel: fluxes per metre = flux / (2 pi R of the surface);
compare the change by collisions, and use the run without collisions to see the error of the straight geometry. Only the run only_d2d2 is a closed problem for a D2 model.
NOT USABLE as it stands (2026-12-26, note run10-pump-and-loop): it leaves out surface 74, a half transparent plate across the space that turns D into D2 (the 4 % that the balance
below misses) and sends half of the D2 back; our geometry has no such plate. Use run10_balance.py for the balance and PLASMA=run10 of coupling_test_inputs.py (plate away) for a fair comparison.
  python3 real_case_model.py eirene <iterations to leave out> <case> ...    (matplotlib/3.10.9-gfbf-2026.1 SciPy-bundle/2026.05-gfbf-2026.1): writes <case>/below.json
  python3 real_case_model.py model <case> <mesh size [m]>                  (modules of the solver)"""
import glob, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.abspath(HERE + "/../../..")
walls = np.array([*range(39, 74), *range(75, 82), *range(89, 103)]); gates = np.array([104, 105]); K = 11604.518
if sys.argv[1] == "eirene":
    skip, cases = int(sys.argv[2]), [os.path.abspath(c) for c in sys.argv[3:]]; os.chdir(HERE); sys.argv = sys.argv[:1]
    exec(open("noise.py").read().split('K=["30"')[0]); K = 11604.518
    p = subdivertor_fluxes(read_eirene_data_fields(R + "shielded_kn2p5_nocoll/fort.44"), seg, st); outline = Path(p.p0)
    for c in cases:
        t = []
        for f in sorted(glob.glob(c + "/snap/fort.44.*"))[skip:]:
            e = {k.replace(" ", ""): np.asarray(v, float) for k, v in read_eirene_data_fields(f).items() if "wld" in k}; m, a, rm, ra, E = (e[q + "(0)"] for q in ("wldnm", "wldna", "wldrm", "wldra", "ewldm"))
            t.append(np.concatenate([(a[walls - 1] - ra[walls - 1]) / 2, m[gates - 1], m[gates - 1] * E[gates - 1], -rm[gates - 1], [m[102], (.95 * a[102] - ra[102]) / 2, rm[102]]]))
        t = np.array(t); m, s = t.mean(0), t.std(0, ddof=1) / len(t)**.5; n = len(walls); d = c + "/b2mn.exe.dir/"
        g = read_triangle_mesh_us(d + "fort.33", d + "fort.34", d + "fort.35"); tria = TriangleGrid(g.nodes, g.cells, g.plasma_cell); f46 = read_eirene_data_fields(d + "fort.46"); ins = subdivertor_triangles(tria, outline)[1]
        x = tria.nodes[tria.cells[ins]]; A = .5 * abs((x[:, 1, 0] - x[:, 0, 0]) * (x[:, 2, 1] - x[:, 0, 1]) - (x[:, 1, 1] - x[:, 0, 1]) * (x[:, 2, 0] - x[:, 0, 0])); d2 = neutrals(f46, tria, "m", 4)
        out = dict(made=m[:n].tolist(), down=m[n:n + 2].tolist(), energy=(m[n + 2:n + 4] / m[n:n + 2]).tolist(), own=m[n + 4:n + 6].tolist(), pump_hits=m[n + 6], made_pump=m[n + 7], err=[(s[n + i] / m[n + i]) for i in (0, 1, 4, 5, 6)], skip=-len(t),
                   n=float(np.average(d2.n[ins], weights=A)), T=float(np.average(d2.t[ins], weights=A * d2.n[ins]) * K))
        json.dump(out, open(c + "/below.json", "w")); src = sum(out["made"]) + out["made_pump"] + sum(out["down"]); lost = .05 * out["pump_hits"]
        print("%-16s %d iterations: down %s (T %s K), made %.3g, up %s, pump hits %.4g (reflected %.4g), balance out / in %.4f, n %.3g T %.0f K" % (os.path.basename(c), len(t), out["down"], np.round(np.array(out["energy"]) / 2 * K), sum(out["made"]) + out["made_pump"], out["own"], out["pump_hits"], m[n + 8], (sum(out["own"]) + lost) / src, out["n"], out["T"]))
    sys.exit()
sys.path[:0] = [W, HERE]
from collisions import dvm, hot
from collisions.gas import rate_d2
from collisions.coupling import match, read_surfaces
from coupling_spectrum import inflow
from radiosity.geometry import load_geometry
case, h = os.path.abspath(sys.argv[2]), float(sys.argv[3]); d = json.load(open(case + "/below.json")); geo = load_geometry(W + "/geometries/jt60sa_subdivertor_run10.toml")
S = read_surfaces("/data/leuven/380/vsc38070/solps-iter/runs/JT60SA_narrow_Donly/shielded_kn2p5_nocoll/eirene_add_surfaces.input.json"); ring = {i: np.pi * (s[0, 0] + s[1, 0]) for i, s in S.items()}      # 2 pi R
behind = [*range(55, 68)]            # surfaces beside and behind the pump surface: what they release comes out through it
R_pump = np.pi * (2.1326 + 2.354)
def released(p):
    q = match(p, {k: v for k, v in S.items() if k not in behind}, far=.03); pump = p["label"] == "pump"; q[pump] = 0; out = np.zeros(len(q)); back = d["made_pump"]
    for i, r in zip(walls, d["made"]):
        k = q == i
        if i in behind or not k.any(): back += max(r, 0)
        else: out[k] = max(r, 0) / ring[i] / p["length"][k].sum()
    out[pump] = back / R_pump / p["length"][pump].sum(); return out
edge = [S[i][1] - S[i][0] for i in gates]; down = [np.array([v[1], -v[0]]) / np.hypot(*v) for v in edge]; down = [n if n[1] < 0 else -n for n in down]; Lg = [np.hypot(*v) * ring[i] for v, i in zip(edge, gates)]
parts, info = inflow(case + "/run.log", d["skip"], d["down"], d["energy"], Lg, down, own=d["own"]); gas = dict(zip(("gate1", "gate2"), parts))
print(os.path.basename(case), "| D2 coming down: hot share %s, energy share %s, T of the cold part %s K" % (*info.T[:2].round(3), info[:, 2].round()))
R3 = np.array([R_pump, ring[104], ring[105]]); src = sum(d["made"]) + d["made_pump"] + sum(d["down"]); e = np.array([.05 * d["pump_hits"], *d["own"]]) / src; print("   %-28s pumped %.4f, up %.4f %.4f | n %.3g T %.0f K" % ("EIRENE", *e, d["n"], d["T"]))
kw = dict(T_wall=812., zeta_pump=.05, released=released, D=32, tol=1e-5); mesh = None; first = None
for name, f in (("no collisions", lambda: dvm.solve(geo, h, gas, rate=0, S=28, T_max=150000., mesh=mesh, **kw)), ("BGK, rate of EIRENE", lambda: dvm.solve(geo, h, gas, rate=dvm.RATE_EIRENE, S=28, T_max=150000., accelerate=True, mesh=mesh, **kw)),
                ("BGK, real viscosity", lambda: dvm.solve(geo, h, gas, rate=rate_d2, S=28, T_max=150000., accelerate=True, mesh=mesh, **kw)), ("two gases, ES-BGK (real D2)", lambda: hot.solve(geo, h, gas, prandtl=2 / 3, es=True, mesh=mesh, **kw))):
    s = f(); mesh = s["mesh"]; x = np.array([*s["fractions"].values()]) * s["inflow"] * R3; per = x / src; w = mesh.area; first = per if first is None else first
    print("   %-28s pumped %.4f, up %.4f %.4f | n %.3g T %.0f K | change by collisions %s %% | flux back on the torus / source %.4f" % (name, *per, np.average(s["n"], weights=w), np.average(s["T"], weights=w * s["n"]), (100 * (per / first - 1)).round(1), per.sum()), flush=True)
