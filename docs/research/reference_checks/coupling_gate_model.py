"""Closed loop EIRENE <-> collision model, from the same EIRENE run as the view factor model (case "loop" of coupling_test_inputs.py).
Open gates that count both directions. EIRENE gives, for the plasma and for one unit of D2 returned through every gate:
  D2 set free at every wall below (wldrm: made there by D), D2 that comes down through the gates (-wldrm), and D2 that EIRENE itself takes up
  through a gate, straight from a wall (wldnm). collisions/dvm.py gets the first two and gives all that goes up; the third part is already
in EIRENE, so only the difference is returned. Repeated until that no longer changes (EIRENE's part is linear, dvm's is not).
  python3 coupling_gate_model.py eirene <folder with loop/ and open/> ...   (several = repeats, averaged; matplotlib/3.10.9-gfbf-2026.1 SciPy-bundle/2026.05-gfbf-2026.1)
  python3 coupling_gate_model.py model [T of the D2 that comes down, K]      (modules of the solver)
Environment COLLISIONS: which models to run (collisions/model.py), default "none eirene"; "real" is real D2."""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = "/tmp/claude-2538070/gate.json"
if sys.argv[1] == "eirene":
    os.chdir(HERE); folders = sys.argv[2:]; sys.argv = sys.argv[:1]
    exec(open("noise.py").read().split('K=["30"')[0])
    out = []
    for case in ("loop", "open"):
        runs = []
        for f in folders:
            e = read_eirene_data_fields(f"{f}/{case}/b2mn.exe.dir/fort.44"); e = {k.replace(" ", ""): v for k, v in (e if isinstance(e, dict) else vars(e)).items()}
            runs.append(e)
        out.append({q: {s: np.mean([np.asarray(e[f"{q}({s})"], float)[:105] for e in runs], 0).tolist() for s in range(1, 10)} for q in ("wldnm", "wldna", "wldrm", "wldra")})
    json.dump(out, open(OUT, "w")); sys.exit()
W = os.path.abspath(HERE + "/../../.."); sys.path.insert(0, W)
from collisions import model
from collisions.coupling import SUBDIVERTOR, match, read_surfaces
from radiosity.constants import K_B, M_D2
from radiosity.geometry import load_geometry
runs = json.load(open(OUT)); E = runs[0]
S = read_surfaces("/data/leuven/380/vsc38070/solps-iter/runs/JT60SA_narrow_Donly/shielded_kn2p5_nocoll/eirene_add_surfaces.input.json"); geo = load_geometry(W + "/geometries/jt60sa_subdivertor.toml")
walls = np.array([i for i in SUBDIVERTOR if i < 104]); gate = {"gate1": 104, "gate2": 105}; unit = np.array([3.5815e21 / 2, 2.3414e21 / 2])
Tdown = float(sys.argv[2]) if len(sys.argv) > 2 else 1000.
part = lambda q: np.stack([sum(np.array(E[q][str(s)]) for s in ss) for ss in (range(1, 8), [8], [9])])
free, came, up = part("wldrm")[:, walls - 1], -part("wldrm")[:, [103, 104]], part("wldnm")[:, [103, 104]]
print("from the plasma [1/s]: D2 made at the walls below %.4g, D2 down through the gates %s, D2 straight up from the walls %s" % (free[0].sum(), came[0], up[0]))
mesh = None
for name in os.environ.get("COLLISIONS", "none eirene").split():
    a, start, t = np.zeros(2), None, time.time()
    for step in range(12):
        w = np.array([1, *(a / unit)]); rel = w @ free; down = w @ came
        def released(p):
            q = match(p, S); out = np.zeros(len(q))
            for i, r in zip(walls, rel): out[q == i] = r / p["length"][q == i].sum()
            return out
        gas, Lg = {}, {g: np.hypot(*(S[i][1] - S[i][0])) for g, i in gate.items()}
        for j, g in enumerate(gate): gas[g] = {"n": down[j] / Lg[g] * 2 * np.sqrt(np.pi) / np.sqrt(2 * K_B * Tdown / M_D2), "T": Tdown}
        s = model.solve(geo, .015, gas, collisions=name, absorbance=None, D=48, S=int(os.environ.get("S", 16)), mesh=mesh, start=start, released=released, tol=1e-6, T_max=max(Tdown, 1000.)); mesh, start = s["mesh"], s
        f = np.array(list(s["fractions"].values())) * s["inflow"]; new = f[1:] - w @ up
        print(f"   {name}, round {step}: pumped {f[0]:.4g}, returned {new[0]:.4g} {new[1]:.4g}, change {abs(new - a).max() / new.max():.1e}"); done = abs(new - a).max() < 1e-4 * new.max(); a = new
        if done: break
    src = rel.sum() + down.sum(); print(f"{name}, per D2 made or coming down: pumped {f[0] / src:.4f}, up gate 1 {f[1] / src:.4f}, up gate 2 {f[2] / src:.4f}; source {src:.4g}")
    A = mesh.area; print(f"{name}: D2 pumped {f[0]:.5g} [1/s], up through the gates {f[1:]}, mean n {np.average(s['n'], weights=A):.3g} m^-3 (Kn {9e19 / np.average(s['n'], weights=A):.2g}), T {np.average(s['T'], weights=A * s['n']):.0f} K [{time.time() - t:.1f} s]")
if len(runs) > 1:
    o = {q: sum(np.array(runs[1][q][str(s)]) for s in range(1, 10)) for q in ("wldnm", "wldrm")}; print("EIRENE alone, no collisions: D2 pumped %.5g, up through the gates %.4g %.4g, down %.4g %.4g" % (.3 * o["wldnm"][57:65].sum(), *o["wldnm"][[103, 104]], *-o["wldrm"][[103, 104]]))
