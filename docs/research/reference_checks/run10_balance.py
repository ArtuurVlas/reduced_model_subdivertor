"""Closed particle balance of the space below the gates of a frozen-plasma copy of a production run (real_case_inputs.py), and of the pump surface alone, from EIRENE's own output.
Per iteration the surface tallies of snap/fort.44.* and the table "PUMPED FLUX" (absorbed weight, SPUMP) of run.log; nothing is assumed about the pump.
  D2:  down + made at the walls from D = up + absorbed at the pump          D:  down = up + (D -> D2) + absorbed
wldn = arriving, wldr = leaving, particles/s (a D2 counts as one). Gates turned round and ILIIN = -2: wldn = down, -wldr = up.
Last lines: shares per D2 made or coming down, and the mean density and temperature of D2 below the gates (fort.46, last iteration). Written to <folder>/alone.json: what goes in per wall and gate.
Usage: run10_balance.py <iterations to leave out> <folder> ...      ([--no74]: leave surface 74 out, as real_case_compare.py and real_case_model.py did)"""
import glob, json, os, re, sys
import numpy as np
arg = [a for a in sys.argv[1:] if a != "--no74"]; no74 = "--no74" in sys.argv; skip, cases = int(arg[0]), [os.path.abspath(c) for c in arg[1:]]
os.chdir(os.path.dirname(os.path.abspath(__file__))); sys.argv = sys.argv[:1]
exec(open("noise.py").read().split('K=["30"')[0])
walls = np.array([*range(39, 74), *range(75, 82), *range(89, 103)]) - 1; Q = 1.602176634e-19; BAFFLE, PUMP, G = 73, 102, [103, 104]
def pumped(log):
    """One dict {(surface, species): particles/s} per iteration, from the table after the last stratum (sum over strata)."""
    out = []; on = False
    for l in open(log, errors="replace"):
        if "SURFACES, AT WHICH TEST PARTICLES FLUXES ARE REDUCED" in l: on, d = True, {}
        elif on and (m := re.match(r"\s+(-?\d+)\s+(D2?)\s+([\d.E+-]+)\s*$", l)): d[int(m[1]), m[2]] = float(m[3]) / Q
        elif on and "PUMPED FLUX (ATOMIC) PER SPECIES" in l: out.append(d); on = False
    return out
outline = None
for c in cases:
    files = sorted(glob.glob(c + "/snap/fort.44.*")); outline = outline or Path(subdivertor_fluxes(read_eirene_data_fields(R + "shielded_kn2p5_nocoll/fort.44"), seg, st).p0); P = pumped(c + "/run.log"); assert len(P) == len(files), (len(P), len(files)); t = []; E = []
    for f, p in list(zip(files, P))[skip:]:
        e = {k.replace(" ", ""): np.asarray(v, float) for k, v in read_eirene_data_fields(f).items() if k.startswith(("wld", "ewldm"))}; m, a, rm, ra = (e[q + "(0)"] for q in ("wldnm", "wldna", "wldrm", "wldra"))
        E.append(e); w = walls if no74 else np.append(walls, BAFFLE); pD, pM = p.get((103, "D"), 0), p.get((103, "D2"), 0)
        t.append(dict(downM=m[G].sum(), upM=-rm[G].sum(), downD=a[G].sum(), upD=-ra[G].sum(), hitM=m[PUMP], hitD=a[PUMP], outM=rm[PUMP], outD=ra[PUMP], absM=pM, absD=pD,
                      wallD=(a[w] - ra[w]).sum(), wallM=(rm[w] - m[w]).sum(), pumpD=a[PUMP] - ra[PUMP], bafD=a[BAFFLE] - ra[BAFFLE], bafM=rm[BAFFLE] - m[BAFFLE], downM1=m[G[0]], downM2=m[G[1]], E1=e["ewldm(0)"][G[0]], E2=e["ewldm(0)"][G[1]], up1=-rm[G[0]], up2=-rm[G[1]], other=sum(v for k, v in p.items() if k[0] not in (103, -1))))
    n = len(t); x = {k: np.array([i[k] for i in t]) for k in t[0]}
    def show(name, v, per=None):
        v = np.asarray(v); s = v.std(ddof=1) / n**.5
        print("   %-58s %12.5g +- %.1g%s" % (name, v.mean(), s, "" if per is None else "   = %.3f +- %.3f %% of %s" % (100 * (v / x[per[0]]).mean(), 100 * (v / x[per[0]]).std(ddof=1) / n**.5, per[1])))
    print(os.path.basename(c), n, "iterations", "(surface 74 left out)" if no74 else ""); h = ("hitM", "the D2 hits")
    print("  pump surface alone"); show("D2 arriving", x["hitM"]); show("D2 leaving", x["outM"]); show("arriving - leaving", x["hitM"] - x["outM"], h)
    show("D2 absorbed (PUMPED FLUX)", x["absM"], h); show("D arriving", x["hitD"]); show("D leaving as D", x["outD"]); show("D absorbed (PUMPED FLUX)", x["absD"], ("hitD", "the D hits"))
    made = (x["pumpD"] - x["absD"]) / 2; show("D2 made there from D = (arriving - leaving - absorbed) / 2", made, h)
    show("D2 not accounted for: arriving + made - leaving - absorbed", x["hitM"] + made - x["outM"] - x["absM"], h)
    print("  space below the gates"); wall = x["wallD"] / 2; src = x["downM"] + wall + made; x["src"] = src; h = ("src", "D2 made or coming down")
    show("D down", x["downD"]); show("D up", x["upD"]); show("D turned into D2 at the walls", x["wallD"]); show("   of which surface 74", x["bafD"]); show("D turned into D2 at the pump", 2 * made); show("D absorbed", x["absD"])
    show("D not accounted for", x["downD"] - x["upD"] - x["wallD"] - x["pumpD"], ("downD", "D down"))
    show("D2 down", x["downM"]); show("D2 made at the walls and 74", wall); show("D2 made at the pump", made); show("D2 up", x["upM"]); show("D2 absorbed at the pump", x["absM"])
    show("D2 not accounted for: in - out", src - x["upM"] - x["absM"], h); show("   the same with surface 74 (and its D2) left out", src - x["bafD"] / 2 - x["upM"] - x["absM"], h)
    show("check walls: D2 leaving - arriving - made", x["wallM"] - wall, h); show("absorbed on other surfaces below the gates", x["other"])
    s = np.array([x["absM"], x["up1"], x["up2"]]) / src; r = lambda q: np.mean([np.asarray(q(e), float) for e in E], 0)
    d = c + "/b2mn.exe.dir/"; g = read_triangle_mesh_us(d + "fort.33", d + "fort.34", d + "fort.35"); tria = TriangleGrid(g.nodes, g.cells, g.plasma_cell); ins = subdivertor_triangles(tria, outline)[1]
    y = tria.nodes[tria.cells[ins]]; A = .5 * abs((y[:, 1, 0] - y[:, 0, 0]) * (y[:, 2, 1] - y[:, 0, 1]) - (y[:, 1, 1] - y[:, 0, 1]) * (y[:, 2, 0] - y[:, 0, 0])); d2 = neutrals(read_eirene_data_fields(d + "fort.46"), tria, "m", 4)
    N = float(np.average(d2.n[ins], weights=A)); TK = float(np.average(d2.t[ins], weights=A * d2.n[ins]) * 11604.518); W = [int(i) + 1 for i in w] + [PUMP + 1]
    out = dict(shares=s.mean(1).tolist(), err=(s.std(1, ddof=1) / n**.5).tolist(), n=N, T=TK, source=src.mean(), walls=W, made=r(lambda e: [*((e["wldna(0)"][w] - e["wldra(0)"][w]) / 2), 0]).tolist(),
               down=[x["downM1"].mean(), x["downM2"].mean()], energy=[(x["downM%d" % i] * x["E%d" % i]).mean() / x["downM%d" % i].mean() for i in (1, 2)], own=[x["up1"].mean(), x["up2"].mean()], skip=-n)
    out["made"][-1] = made.mean(); json.dump(out, open(c + "/alone.json", "w"))
    print("  shares: pumped %.4f, up gate 1 %.4f, up gate 2 %.4f, +- %s (scatter of the iterations only)" % (*out["shares"], np.round(out["err"], 4)))
    print("  D2 below the gates: n %.4g /m3, T %.0f K; comes down %.3f of the source, mean energy %s eV" % (N, TK, sum(out["down"]) / out["source"], np.round(out["energy"], 2)))
