"""First wall hits from EIRENE (coupling_test_inputs.py) through the exit table, against the EIRENE run with normal walls (shielded_kn2p5_nocoll).
  python3 coupling_test_compare.py eirene <test folder>   (matplotlib/3.10.9-gfbf-2026.1 SciPy-bundle/2026.05-gfbf-2026.1)
  python3 coupling_test_compare.py model                  (modules of the solver)"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = "/tmp/claude-2538070/first_hits.json"
if sys.argv[1] == "eirene":
    os.chdir(HERE); folder = sys.argv[2]; sys.argv = sys.argv[:1]
    exec(open("noise.py").read().split('K=["30"')[0])
    out = {}
    for name, p in (("test", folder + "/b2mn.exe.dir/"), ("reference", R + "shielded_kn2p5_nocoll/")):
        e = read_eirene_data_fields(p + "fort.44"); g = lambda q, s: np.asarray(e["%s(%3d)" % (q, s)] if isinstance(e, dict) else getattr(e, "%s(%3d)" % (q, s)), float)
        out[name] = {q: {s: g(q, s)[:105].tolist() for s in range(1, 10)} for q in ("wldnm", "wldna", "ewldm", "ewlda", "wldpm", "wldpa")}
    json.dump(out, open(OUT, "w"))
else:
    W = os.path.abspath(HERE + "/../../.."); sys.path.insert(0, W)
    from collisions.coupling import SUBDIVERTOR, exit_table, match, read_surfaces, returned
    from radiosity.geometry import load_geometry
    from radiosity.solver import run_model
    d = json.load(open(OUT)); t, r = d["test"], d["reference"]; geo = load_geometry(W + "/geometries/jt60sa_subdivertor.toml"); A = {"gate1": .5, "gate2": .5}
    S = read_surfaces("/data/leuven/380/vsc38070/solps-iter/runs/JT60SA_narrow_Donly/shielded_kn2p5_nocoll/eirene_add_surfaces.input.json")
    m = run_model(.007, .3, {g: [{"n": 1e19, "T": 300., "V": np.zeros(3)}] for g in A}, geometry=geo, absorbance=A, T_reflect={x: 300. for x in A}); k = match(m["panels"], S); outlets, T = exit_table(m, k)
    one = lambda g: run_model(.007, .3, {x: [{"n": 1e19, "T": 300., "V": np.zeros(3)}] if x == g else [] for x in A}, geometry=geo, absorbance=A, T_reflect={x: 300. for x in A})["Y"]
    fine = {s: exit_table(m, k, one(g))[1] for s, g in (("8", "gate1"), ("9", "gate2"))}
    hit = lambda x, s: np.array(x["wldnm"][s]); pump = np.arange(58, 66) - 1; total = better = 0
    for s in "89":
        h = hit(t, s); a = {i: h[i - 1] for i in SUBDIVERTOR if h[i - 1] > 0}
        print("stratum %s: first hits on the sub-divertor %.5g, elsewhere %.3g [1/s]; D atoms anywhere %.3g" % (s, sum(a.values()), h.sum() - sum(a.values()), sum(t["wldna"][s])))
        total = total + returned(T, a); better = better + returned(fine[s], a)
        q = hit(r, s); print("   reference: arriving at gate 1, 2 %.4g %.4g, absorbed there (0.5) %.4g %.4g, pumped (0.3 of the arriving) %.4g" % (q[103], q[104], q[103] / 2, q[104] / 2, .3 * q[pump].sum()))
        c = returned(T, a); print("   coupled  : absorbed at gate 1, 2 %.4g %.4g, pumped %.4g, sum of all %.5g" % (c[1], c[2], c[0], c.sum()))
    q = hit(r, "8") + hit(r, "9"); ref = np.array([.3 * q[pump].sum(), q[103] / 2, q[104] / 2])
    print("fractions pump, gate 1, gate 2: EIRENE %s, EIRENE to the first hit + table %s, difference %s" % ((ref / ref.sum()).round(5), (total / total.sum()).round(5), (total / total.sum() - ref / ref.sum()).round(5)))
    print("same hits, spread within every surface from the view factor model: %s, difference %s" % ((better / better.sum()).round(5), (better / better.sum() - ref / ref.sum()).round(5)))
    for q, w in (("wldnm", "D2"), ("wldna", "D")):
        x = np.array(t[q]["6"]); print("stratum 6 (returned through gate 1, 4e20 D2/s), %-2s arriving: gate 1 %.4g, gate 2 %.4g, sub-divertor walls and pump %.4g, all other surfaces %.4g" % (w, x[103], x[104], x[[i - 1 for i in SUBDIVERTOR if i < 104]].sum(), np.delete(x, [i - 1 for i in SUBDIVERTOR]).sum()))
