"""run10 with the masses on the two D-D2 cards of EIRENE swapped, so that D meets D2 as often as D2 meets D (copy of real10_all, plasma frozen; nothing in solps-iter changes).
xstel.f takes the rate at T x MASSP(card) / mass of the virtual species. As SOLPS writes them: R-H-H2 (D flies) 2/2 = 1, R-H2-H (D2 flies) 1/4. Swapped: 1/2 for both. Rate ~ T^0.25, so 4^0.25 = 1.41 becomes 1.
What EIRENE reads is REAC_SPECS (MASSP, MASST) in eirene_physics_model.input.json; ClassicReactionStrings is only copied to the output (read_json.F). MASST is not used for these cards.
Usage: run10_cards.py make <new folder> <asis|swapped> <fixed|clock>     fixed: seeds of real10_all (the puff always has the clock); clock: recombination stratum from the clock too.
       The five plasma strata keep the seeds ITARG * 1001 whatever the input says (eirmod_infcop.F; NINITL_READ is only read with NPRNLI > 0), but the histories run apart once the collision background differs
       run10_cards.py compare <iterations to leave out> <folder> ... -- <folder> ...   as written -- swapped, +- from the scatter between the runs; needs alone.json of run10_balance.py
       run10_cards.py read <iterations to leave out> <folder> ...        rates and energy exchange from the kept snap/fort.13.* (rates and moments that EIRENE itself uses)"""
import glob, json, struct, subprocess, sys
from pathlib import Path
import numpy as np
AMU, EV = 1.67262e-27, 1.602177e-19      # EIRENE counts masses in proton masses (PMASSA)
def make(new, cards, seeds):
    subprocess.run([sys.executable, str(Path(__file__).with_name("real_case_inputs.py")), "run10", new, "all", "6", "12"], check=True)
    for d in (Path(new), Path(new) / "b2mn.exe.dir"):
        if cards == "swapped":
            f = d / "eirene_physics_model.input.json"; p = json.loads(f.read_text()); R = p["PHYSICS_MODEL"]["SPECIES_SPEC"]["REACTIONS"]; k = 0
            for r in R["REAC_SPECS"]:
                if r["REAC"].strip() in ("R-H-H2", "R-H2-H"): r["MASSP"], r["MASST"] = r["MASST"], r["MASSP"]; k += 1
            assert k == 2, k
            R["ClassicReactionStrings"] = [s.replace("EL   2  1", "EL   1  2") if "R-H-H2 " in s else s.replace("EL   1  2", "EL   2  1") if "R-H2-H " in s else s for s in R["ClassicReactionStrings"]]; f.write_text(json.dumps(p, indent=2))
        if seeds == "clock":
            f = d / "eirene.input.json"; e = json.loads(f.read_text()); k = 0
            def walk(o):
                nonlocal k
                if isinstance(o, dict):
                    if "STRATA" in o and isinstance(o["STRATA"], list): o["STRATA"][-1]["NINITL"] = -1; k += 1
                    for v in o.values(): walk(v)
                elif isinstance(o, list):
                    for v in o: walk(v)
            walk(e); assert k == 1, k; f.write_text(json.dumps(e, indent=2))
def fort13(f):
    b = open(f, "rb").read(); i = 0; out = []
    while i < len(b): n, = struct.unpack_from("<i", b, i); out.append(b[i+4:i+4+n]); i += n + 8
    return out
def read(skip, cases):
    out = []
    from matplotlib.path import Path as Poly
    geo = np.array([[1968,-2485],[2014,-2490],[2057,-2505],[2057,-2575],[2080,-2575],[2150,-2589],[2209,-2629],[2224,-2643],[2131,-2735],[2104,-2707],[2088,-2723],[2106,-2738],[2354,-2986],[2400,-3034],[2396,-3000],[2365,-2969],[2449,-2886],[2449,-2747],[2559,-2747],[2450,-2632],[2400,-2659],[2254,-2506],[2070,-2461],[2057,-2432]]) / 10
    for c in cases:
        d = Path(c); w = (d / "fort.33").read_text().split(); X = np.array(w[1:1 + 3 * int(w[0])], float).reshape(-1, 3)[:, 1:]; w = (d / "fort.34").read_text().split(); M = int(w[0]); P = X[np.array(w[1:1 + 4 * M], int).reshape(M, 4)[:, 1:] - 1]
        A = abs((P[:,1,0]-P[:,0,0])*(P[:,2,1]-P[:,0,1]) - (P[:,1,1]-P[:,0,1])*(P[:,2,0]-P[:,0,0])) / 2; mid = P.mean(1); vol = A * 2 * np.pi * mid[:, 0] * 1e-6; below = Poly(geo).contains_points(mid)
        F = sorted(glob.glob(c + "/snap/fort.13.*"))[skip:] or [c + "/b2mn.exe.dir/fort.13"]; res = []
        for f in F:
            r = fort13(f); N = len(r[3]) // 4; T, n, *V = np.frombuffer(r[0]).reshape(5, N, 4)[:, :M]; V = np.stack(V, -1) / 100; r12, r21 = (np.frombuffer(x).reshape(18, N)[0][:M] for x in r[5:7])
            nD, nM, TD, TM, u, U = n[:, 0] * 1e6, n[:, 3] * 1e6, T[:, 0], T[:, 3], V[:, 0], V[:, 3]; ok = (n[:, 0] > 1e3) & (n[:, 3] > 1e3) & (r12 > 0) & (r21 > 0); d2 = ((u - U)**2).sum(1); m1, m2 = 2 * AMU, 4 * AMU; W = (m1 * u + m2 * U) / (m1 + m2); w2 = (W**2).sum(1)
            T12, T21 = TD + 4/9 * (TM - TD + m2 / 6 * d2 / EV), TM + 4/9 * (TD - TM + m1 / 6 * d2 / EV)      # Holway, as modbgk.f; checked against the T of the virtual species below
            lost = nD * r12 * (1.5 * (TD - T12) * EV + .5 * m1 * ((u**2).sum(1) - w2)) * vol; got = nM * r21 * (1.5 * (T21 - TM) * EV + .5 * m2 * (w2 - (U**2).sum(1))) * vol; q = (r12 / np.maximum(nM, 1e-9)) / (r21 / np.maximum(nD, 1e-9) + 1e-99)
            res.append([x for s in (ok, ok & below) for x in (*np.percentile(q[s], [1, 50, 99]), (nD * r12 * vol)[s].sum() / (nM * r21 * vol)[s].sum(), lost[s].sum() / 1e3, got[s].sum() / 1e3)] + [np.median(abs(T[:, 2] / T21 - 1)[ok & below]), np.median(abs(T[:, 1] / T12 - 1)[ok & below]), np.average(nM[below], weights=vol[below]), np.average(nD[below], weights=vol[below])])
        x = np.array(res); out.append(x.mean(0)); a, s = x.mean(0), x.std(0, ddof=1) / len(x)**.5 if len(x) > 1 else 0 * x[0]; print(d.name, len(x), "iterations")
        for name, o in (("whole run", 0), ("below the gates", 6)):
            loss = 100 * (1 - x[:, o + 5] / x[:, o + 4]); print("  %-16s rate per pair D on D2 / D2 on D: 1, 50, 99 %% of the cells %.4f %.4f %.4f; collisions %.4f; D loses %.2f +- %.2f kW, D2 gets %.2f +- %.2f kW: %.2f %% gone" % (name, *a[o:o + 4], a[o + 4], s[o + 4], a[o + 5], s[o + 5], loss.mean()))
        print("  check, T of the virtual species against the formula (median): %.1e %.1e; volume mean below: D2 %.4g, D %.4g /m3" % tuple(a[12:]))
    return np.array(out)
def compare(skip, one, two):
    def runs(cases):
        r = read(skip, cases); j = [json.load(open(c + "/alone.json")) for c in cases]; assert all(i["skip"] < 0 for i in j); sh, src = np.array([i["shares"] for i in j]), np.array([i["source"] for i in j])
        return {"D2 hits on the pump [1e21/s]": sh[:, 0] * src / .05e21, "D2 pumped [1e21/s]": sh[:, 0] * src / 1e21, "D2 made or coming down below [1e21/s]": src / 1e21, "pumped share": sh[:, 0], "share up gate 1": sh[:, 1], "share up gate 2": sh[:, 2],
                "D2 density below [1e19 /m3]": r[:, 14] / 1e19, "D density below [1e17 /m3]": r[:, 15] / 1e17, "D loses, whole run [kW]": r[:, 4], "D2 gets, whole run [kW]": r[:, 5], "D loses, below [kW]": r[:, 10], "D2 gets, below [kW]": r[:, 11]}
    a, b = runs(one), runs(two); e = lambda x: x.std(ddof=1) / len(x)**.5
    for k in a: print("  %-40s %9.4f +- %.4f   %9.4f +- %.4f   change %+.1f +- %.1f %%" % (k, a[k].mean(), e(a[k]), b[k].mean(), e(b[k]), 100 * (b[k].mean() / a[k].mean() - 1), 100 * np.hypot(e(a[k]) / a[k].mean(), e(b[k]) / b[k].mean())))
if sys.argv[1] == "make": make(*sys.argv[2:5])
elif sys.argv[1] == "compare": i = sys.argv.index("--"); compare(int(sys.argv[2]), sys.argv[3:i], sys.argv[i + 1:])
else: read(int(sys.argv[2]), sys.argv[3:])
