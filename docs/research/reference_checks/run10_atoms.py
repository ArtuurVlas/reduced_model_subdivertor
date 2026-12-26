"""D and D2 below the gates of run10 with frozen plasma (real_case_inputs.py): EIRENE against collisions/atoms.py with EIRENE's own rates. Closed problem: in go only the D and D2 that EIRENE
counts coming down through gates 104 and 105; all D2 made at walls, plate 74 and pump is up to the model. Geometry as in EIRENE (jt60sa_subdivertor_run10_plates.toml).
Known differences: EIRENE is a torus, the model a straight channel (flux per metre = flux / (2 pi R), brought back the same way per exit); D comes down as one gas at rest per gate with EIRENE's flux
and mean energy (no spectrum of D was asked for), D2 with its spectrum (coupling_spectrum.py); a reflected D leaves with the cosine law, in EIRENE by the table.
  python3 run10_atoms.py eirene <case>             (matplotlib/3.10.9-gfbf-2026.1 SciPy-bundle/2026.05-gfbf-2026.1): writes <out>/<name of the case>.json, reads only
  python3 run10_atoms.py model <case> <mesh size [m]> [h: D as two gases] [no74: without plate 74] [cards: isotope factor 1/2 for D-D2 both ways] ...    (modules of the solver)"""
import glob, json, os, re, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.abspath(HERE + "/../../.."); OUT = "/scratch/leuven/380/vsc38070/claude_keep/atoms/run10/"; K = 11604.518; Q = 1.602176634e-19
walls = np.array([*range(39, 74), *range(75, 82), *range(89, 103)]) - 1; gates = np.array([103, 104]); case = os.path.abspath(sys.argv[2]); name = os.path.basename(case); args = sys.argv[3:]
if sys.argv[1] == "eirene":
    skip = json.load(open(case + "/alone.json"))["skip"]; os.chdir(HERE); sys.argv = sys.argv[:1]
    exec(open("noise.py").read().split('K=["30"')[0]); files = sorted(glob.glob(case + "/snap/fort.44.*")); P = []; on = False
    for l in open(case + "/run.log", errors="replace"):                                  # table PUMPED FLUX of every iteration, ampere of particles
        if "SURFACES, AT WHICH TEST PARTICLES FLUXES ARE REDUCED" in l: on, d = True, {}
        elif on and (m := re.match(r"\s+(-?\d+)\s+(D2?)\s+([\d.E+-]+)\s*$", l)): d[int(m[1]), m[2]] = float(m[3]) / Q
        elif on and "PUMPED FLUX (ATOMIC) PER SPECIES" in l: P.append(d); on = False
    assert len(P) == len(files); t = []
    for f, p in list(zip(files, P))[skip:]:
        e = {k.replace(" ", ""): np.asarray(v, float) for k, v in read_eirene_data_fields(f).items() if "wld" in k}; a, ra, m, rm, Ea, Em = (e[q + "(0)"] for q in ("wldna", "wldra", "wldnm", "wldrm", "ewlda", "ewldm"))
        t.append(dict(down_D=a[gates], up_D=-ra[gates], down_D2=m[gates], up_D2=-rm[gates], E_D=Ea[gates] * a[gates], E_D2=Em[gates] * m[gates], pumped_D=p.get((103, "D"), 0), pumped_D2=p.get((103, "D2"), 0),
                      turned=[(a[walls] - ra[walls]).sum(), a[73] - ra[73], a[102] - ra[102] - p.get((103, "D"), 0)], hits_74=[a[73], m[73]], hits_pump=[a[102], m[102]]))
    x = {k: np.array([i[k] for i in t], float) for k in t[0]}; r = {k: v.mean(0).tolist() for k, v in x.items()}; r["err"] = {k: (v.std(0, ddof=1) / len(v)**.5).tolist() for k, v in x.items()}
    r["E_D"], r["E_D2"] = (np.array(r["E_D"]) / r["down_D"]).tolist(), (np.array(r["E_D2"]) / r["down_D2"]).tolist(); r["skip"] = skip
    outline = Path(subdivertor_fluxes(read_eirene_data_fields(R + "shielded_kn2p5_nocoll/fort.44"), seg, st).p0); d = case + "/b2mn.exe.dir/"; g = read_triangle_mesh_us(d + "fort.33", d + "fort.34", d + "fort.35"); tria = TriangleGrid(g.nodes, g.cells, g.plasma_cell)
    ins = subdivertor_triangles(tria, outline)[1]; y = tria.nodes[tria.cells[ins]]; A = .5 * abs((y[:, 1, 0] - y[:, 0, 0]) * (y[:, 2, 1] - y[:, 0, 1]) - (y[:, 1, 1] - y[:, 0, 1]) * (y[:, 2, 0] - y[:, 0, 0])); f46 = read_eirene_data_fields(d + "fort.46")
    for s, q in (("D", ("a", 2)), ("D2", ("m", 4))):
        z = neutrals(f46, tria, *q); n, T = z.n[ins], np.nan_to_num(z.t[ins]) * K; r["n_" + s], r["T_" + s] = float(np.average(n, weights=A)), float(np.average(T, weights=A * n)); r["field_" + s] = [n.tolist(), T.tolist()]
    r["middle"], r["area"] = y.mean(1).tolist(), A.tolist(); os.makedirs(OUT, exist_ok=True); json.dump(r, open(OUT + name + ".json", "w"))
    print(name, {k: v for k, v in r.items() if k not in ("field_D", "field_D2", "middle", "area", "err")}); sys.exit()
sys.path[:0] = [W, HERE]
from collisions import atoms, dvm, model
from collisions.coupling import read_surfaces
from coupling_spectrum import inflow
from radiosity.constants import K_B
from radiosity.geometry import load_geometry
from radiosity.mesh import build_mesh
h = float(args[0]); d = json.load(open(OUT + name + ".json")); geo = load_geometry(W + "/geometries/jt60sa_subdivertor_run10_plates.toml"); S = read_surfaces(case + "/eirene_add_surfaces.input.json", [*range(39, 106)])
if "no74" in args: geo["plates"] = geo["plates"][:1]
ring = lambda s: np.pi * (s[0, 0] + s[1, 0]); edge = [S[i][1] - S[i][0] for i in (104, 105)]; down = [np.array([v[1], -v[0]]) / np.hypot(*v) for v in edge]; down = [n if n[1] < 0 else -n for n in down]
R_out = np.array([ring(S[103]), ring(S[104]), ring(S[105])]); L = [np.hypot(*v) * r for v, r in zip(edge, R_out[1:])]
D2 = dict(zip(("gate1", "gate2"), inflow(case + "/run.log", d["skip"], d["down_D2"], d["E_D2"], L, down, own=d["up_D2"])[0])); D = {}
for g, F, E, l in zip(("gate1", "gate2"), d["down_D"], d["E_D"], L):
    gas = lambda F, E: {"n": F / l / np.sqrt(E * Q / (4 * np.pi * atoms.M_D)), "T": E / 2 * K, "V": np.zeros(3)}      # flux n sqrt(k T / (2 pi m)), energy 2 k T
    D[g] = [gas(F / 2, E / 5), gas(F / 2, 9 * E / 5)] if "h" in args else [gas(F, E)]
P, nodes, tri, _ = build_mesh(geo, h); mesh = dvm.Mesh(nodes, tri, P, 24); w = mesh.area; t = time.time()
kind = dict(collisions="none") if name.endswith("none") else dict(collisions="eirene", pairs=("D2-D2",) if "only" in name else atoms.PAIRS)
s = atoms.solve(geo, h, D2, atoms=D, reflection=atoms.Reflection(fixed=(.1, .1), lowest=.1), zeta_pump=.05, T_wall=812., mesh=mesh, symmetric=0.5 if "cards" in args else False, **kind); a = s["atoms"]
into = sum(d["down_D"]) + 2 * sum(d["down_D2"]); per = lambda f: np.array([f[k] for k in ("pumped", "gate1", "gate2")]) * s["inflow"] * R_out / into; e = {"D": np.array([d["pumped_D"], *d["up_D"]]) / into, "D2": 2 * np.array([d["pumped_D2"], *d["up_D2"]]) / into}
print("%s, %g mm, %d triangles, %s: in: D %.4g (%s eV), D2 %.4g (%s eV) 1/s; %d rounds, %.0f s; balance of the model %.6f, all out / all in on the torus %.4f" % (name, h * 1e3, mesh.K, " ".join(args[1:]), sum(d["down_D"]), np.round(d["E_D"], 1), sum(d["down_D2"]), np.round(d["E_D2"], 2), s["rounds"], time.time() - t, s["balance"], per(s["fractions"]).sum()))
row = lambda n, x, y: print("   %-28s" % n + "  ".join("%.4g | %.4g (%+.1f %%)" % (i, j, 100 * (i / j - 1)) for i, j in zip(x, y)))
print("   share of the nuclei that come in, model | EIRENE: pumped, up gate 1, up gate 2"); row("all", per(s["fractions"]), e["D"] + e["D2"]); row("as D", per(s["D"]), e["D"]); row("as D2", per(s["D2"]), e["D2"])
seg = P["segment"]; back = lambda k: (a["stuck"][k] * np.pi * (P["p0"][k, 0] + P["p1"][k, 0])).sum() / into; f = P["label"] == "pump"
row("turned: walls, plate 74, pump", [back((seg != "plate74") & ~f), back(seg == "plate74"), back(f)], np.array(d["turned"]) / into)
row("D: density, T", [np.average(a["n"], weights=w), np.average(a["T"], weights=w * a["n"])], [d["n_D"], d["T_D"]]); row("D2: density, T", [np.average(s["n"], weights=w), np.average(s["T"], weights=w * s["n"])], [d["n_D2"], d["T_D2"]])
c = mesh.xy[mesh.tri].mean(1); y, A = np.array(d["middle"]), np.array(d["area"]); side = lambda x: np.where(np.cross(S[74][1] - S[74][0], x - S[74][0]) > 0, 0, 1)
for g, n in ((0, "above plate 74"), (1, "below plate 74")):
    k, m = side(c) == g, side(y) == g
    row(n + ": n D, n D2", [np.average(a["n"][k], weights=w[k]), np.average(s["n"][k], weights=w[k])], [np.average(np.array(d["field_" + z][0])[m], weights=A[m]) for z in ("D", "D2")])
rng = np.random.default_rng(1).dirichlet([1, 1, 1], 400); y3 = mesh.xy[mesh.tri]; row3 = []                       # the same numbers as run10_tilt.py
for i in (104, 105):
    p0, p1 = S[i] if S[i][1, 0] > S[i][0, 0] else S[i][::-1]; e_ = (p1 - p0) / np.hypot(*(p1 - p0)); n_ = np.array([e_[1], -e_[0]]); z = np.einsum("pk,ckx->cpx", rng, y3) - p0
    k = ((z @ e_ > 0) & (z @ e_ < np.hypot(*(p1 - p0))) & (z @ n_ > 0) & (z @ n_ < .03)).mean(1) * w * 2 * np.pi * c[:, 0]; jD, jM = k @ (a["n"][:, None] * a["u"]), k @ (s["n"][:, None] * s["u"])
    row3.append("D %+.2f [%+.4f m], D2 [%+.4f m]" % (jD @ e_ / (jD @ n_), jD @ e_ / into, 2 * jM @ e_ / into))
print("   first 3 cm below gate 1 | gate 2, flux along the gate / down [along, per nucleus in]: " + " | ".join(row3))
if "exchange" in s: print("   energy D -> D2: given %.4g, arrives %.4g W/m" % s["exchange"]["energy"])
sys.stdout.flush()
