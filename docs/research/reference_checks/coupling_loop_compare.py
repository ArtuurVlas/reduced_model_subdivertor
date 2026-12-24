"""Closed loop EIRENE <-> view factor model with open gates, against EIRENE alone (cases "loop" and "open" of coupling_test_inputs.py).
EIRENE is linear for a fixed plasma: first hits = h0 (from the plasma) + a1 h8 + a2 h9 (from one unit returned through gate 1, 2), and
(a1, a2) = gate rows of the exit table times the first hits. A 2 x 2 system closes the loop exactly.
  python3 coupling_loop_compare.py eirene <folder with open/ and loop/> ...   (several = repeats with other random numbers; matplotlib/3.10.9-gfbf-2026.1 SciPy-bundle/2026.05-gfbf-2026.1)
  python3 coupling_loop_compare.py model                                  (modules of the solver)"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = "/tmp/claude-2538070/loop.json"; Q = ("wldnm", "wldna", "ewldm", "ewlda", "wldrm", "wldra")
if sys.argv[1] == "eirene":
    os.chdir(HERE); folders = sys.argv[2:]; sys.argv = sys.argv[:1]
    exec(open("noise.py").read().split('K=["30"')[0])
    out = []
    for folder in folders:
        out.append({})
        for name in ("open", "loop"):
            e = read_eirene_data_fields(f"{folder}/{name}/b2mn.exe.dir/fort.44"); e = {k.replace(" ", ""): v for k, v in (e if isinstance(e, dict) else vars(e)).items()}
            out[-1][name] = {q: {s: np.asarray(e[f"{q}({s})"], float)[:105].tolist() for s in range(1, 10)} for q in Q}
    json.dump(out, open(OUT, "w")); sys.exit()
W = os.path.abspath(HERE + "/../../.."); sys.path.insert(0, W)
from collisions.coupling import SUBDIVERTOR, exit_table, match, read_surfaces
from radiosity.geometry import load_geometry
from radiosity.solver import run_model
runs = json.load(open(OUT)); g = lambda c, q, strata: sum(np.array(d[c][q][str(s)]) for s in strata); plasma = range(1, 8)
S = read_surfaces("/data/leuven/380/vsc38070/solps-iter/runs/JT60SA_narrow_Donly/shielded_kn2p5_nocoll/eirene_add_surfaces.input.json"); geo = load_geometry(W + "/geometries/jt60sa_subdivertor.toml")
gas = {x: [{"n": 1e19, "T": 300., "V": np.zeros(3)}] for x in ("gate1", "gate2")}
m = run_model(.007, .3, gas, geometry=geo); k = match(m["panels"], S)       # gates fully open: all that reaches them leaves
# where the first hits land within a surface: nearly all are D2 set free by D at the walls (reviewer: 96 %), so their flight, not that of the inflow
def flight(d):
    free = sum(np.array(d["loop"]["wldrm"][str(s)]) for s in range(1, 10)); L = m["panels"]["length"]
    e = np.array([free[i - 1] * l / L[k == i].sum() if i < 104 else 0. for i, l in zip(k, L)]); return m["F"].T @ e
walls = np.array([i for i in SUBDIVERTOR if i < 104]); pump = np.arange(58, 66)
for label, spread in (("even spread of the hits", None), ("spread of the hits as the D2 from the walls flies", flight)):
    table = []
    for d in runs:
      outlets, T = exit_table(m, k, spread and spread(d)); X = np.stack([T[i] for i in walls], 1)     # (pump, gate 1, gate 2) x surface
      h0, h8, h9 = (g("loop", "wldnm", s)[walls - 1] for s in (plasma, [8], [9]))
      unit = [3.5815e21 / 2, 2.3414e21 / 2]                       # molecules/s started in strata 8, 9
      G = X[1:]; a = np.linalg.solve(np.eye(2) - np.stack([G @ h8 / unit[0], G @ h9 / unit[1]], 1), G @ h0)
      f = a / unit; tot = lambda q: g("loop", q, plasma) + f[0] * g("loop", q, [8]) + f[1] * g("loop", q, [9])
      first = h0 + f[0] * h8 + f[1] * h9; got = X @ first; D = tot("wldna")
      o = lambda q: g("open", q, range(1, 10)); ref_pump = .3 * o("wldnm")[pump - 1].sum(); rD = o("wldna")
      rows = [("D2 pumped", ref_pump, got[0]), ("D pumped (5 %)", .05 * rD[pump - 1].sum(), .05 * D[pump - 1].sum()),
              ("D2 up through gate 1", o("wldnm")[103], tot("wldnm")[103] + a[0]), ("D2 up through gate 2", o("wldnm")[104], tot("wldnm")[104] + a[1]),
              ("D2 down through gate 1", -o("wldrm")[103], -tot("wldrm")[103]), ("D2 down through gate 2", -o("wldrm")[104], -tot("wldrm")[104]),
              ("D up through gate 1", rD[103], D[103]), ("D up through gate 2", rD[104], D[104]), ("D down through gate 1", -o("wldra")[103], -tot("wldra")[103]), ("D down through gate 2", -o("wldra")[104], -tot("wldra")[104]),
              ("D hits on the walls below", rD[walls - 1].sum(), D[walls - 1].sum())]
      made = lambda na, ra: (na[walls - 1].sum() - ra[walls - 1].sum() - .05 * na[pump - 1].sum()) / 2
      qr, qc = made(rD, o("wldra")) - o("wldrm")[[103, 104]].sum(), made(D, tot("wldra")) - tot("wldrm")[[103, 104]].sum()
      rows += [("pumped / D2 made or coming down", ref_pump / qr, got[0] / qc), ("up gate 1 / the same", rows[2][1] / qr, rows[2][2] / qc), ("up gate 2 / the same", rows[3][1] / qr, rows[3][2] / qc)]
      table.append([(x, y) for _, x, y in rows])
    t = np.array(table); n = len(t); mean = t.mean(0); dif = t[..., 1] / t[..., 0] - 1; err = lambda x: x.std(0, ddof=1) / n**.5 if n > 1 else np.nan * x[0]
    print(label, "(%d pairs of runs; +- from their scatter)" % n)
    for (name, _, _), (x, y), q, w in zip(rows, mean, dif.mean(0), err(dif)): print("   %-32s EIRENE %.4g  coupled %.4g  %+.2f %% +- %.2f" % (name, x, y, 100 * q, 100 * w))
    print("   returned by the table: %.4g %.4g molecules/s; of one unit returned, first hits below again: %.4f %.4f" % (*a, h8.sum() / unit[0], h9.sum() / unit[1]))
