"""Only the part below the gates: what goes in is taken from EIRENE alone with collisions (case open_coll), what comes out is compared.
In: D2 made by D at every wall, D2 down through the gates. Out: pumped, up through the gates. The temperature of the D2 that comes down is not
known from fort.44 (only the energy of what goes up): scanned.
  python3 coupling_below_gates.py eirene <case with snap/> [first iteration]    (matplotlib/3.10.9-gfbf-2026.1 SciPy-bundle/2026.05-gfbf-2026.1)
  python3 coupling_below_gates.py model <T> [mesh size] [prandtl]               (modules of the solver)
<T> can also be a case like the first one with the gates turned round (FLIP=1): then its energy spectrum is used (coupling_spectrum.py); env S, D, TMAX"""
import glob, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = "/tmp/claude-2538070/below.json"; walls = np.array([*range(39, 74), *range(75, 82), *range(89, 103)]); pump = range(58, 66)
if sys.argv[1] == "eirene":
    os.chdir(HERE); case = sys.argv[2]; first = int(sys.argv[3]) if len(sys.argv) > 3 else 10; sys.argv = sys.argv[:1]
    exec(open("noise.py").read().split('K=["30"')[0])
    t = []
    for f in sorted(glob.glob(case + "/snap/fort.44.*"))[first:]:
        e = {k.replace(" ", ""): np.asarray(v, float) for k, v in read_eirene_data_fields(f).items() if k.startswith(("wld", "ewld"))}
        q = {n: sum(e[f"{n}({s})"][:105] for s in range(1, 10)) for n in ("wldna", "wldra", "wldnm", "wldrm")}; up = sum(e[f"wldnm({s})"][:105] * e[f"ewldm({s})"][:105] for s in range(1, 10))
        z = np.array([.05 if i in pump else 0. for i in walls]); made = ((1 - z) * q["wldna"][walls - 1] - q["wldra"][walls - 1]) / 2
        t.append(np.concatenate([made, -q["wldrm"][[103, 104]], [.3 * q["wldnm"][57:65].sum()], q["wldnm"][[103, 104]], up[[103, 104]]]))
    t = np.array(t); m = t.mean(0); n = len(walls); json.dump(dict(made=m[:n].tolist(), down=m[n:n + 2].tolist(), out=m[n + 2:n + 5].tolist(), err=(t.std(0, ddof=1) / len(t)**.5)[n + 2:n + 5].tolist(), Eup=(m[n + 5:] / m[n + 3:n + 5]).tolist()), open(OUT, "w"))
    b = t[:, :n + 2].sum(1); r = t[:, n + 2:n + 5] / b[:, None]; print("made %.4g down %s; out / in: %s +- %s; balance %.4f; mean energy going up %s eV" % (m[:n].sum(), m[n:n + 2], r.mean(0).round(4), (r.std(0, ddof=1) / len(r)**.5).round(4), m[n + 2:n + 5].sum() / m[:n + 2].sum(), (m[n + 5:] / m[n + 3:n + 5]).round(4))); sys.exit()
W = os.path.abspath(HERE + "/../../.."); sys.path.insert(0, W)
from collisions import dvm
from collisions.coupling import match, read_surfaces
from radiosity.constants import K_B, M_D2
from radiosity.geometry import load_geometry
d = json.load(open(OUT)); flip = sys.argv[2] if "/" in sys.argv[2] else None; T = float(os.environ.get("TMAX", 40000)) if flip else float(sys.argv[2]); size = float(sys.argv[3]) if len(sys.argv) > 3 else .015; pr = float(sys.argv[4]) if len(sys.argv) > 4 else 1.
S = read_surfaces("/data/leuven/380/vsc38070/solps-iter/runs/JT60SA_narrow_Donly/shielded_kn2p5_nocoll/eirene_add_surfaces.input.json"); geo = load_geometry(W + "/geometries/jt60sa_subdivertor.toml")
def released(p):
    q = match(p, S); out = np.zeros(len(q))
    for i, r in zip(walls, d["made"]): out[q == i] = max(r, 0) / p["length"][q == i].sum()
    return out
gas = {g: {"n": x / np.hypot(*(S[i][1] - S[i][0])) * 2 * np.sqrt(np.pi) / np.sqrt(2 * K_B * T / M_D2), "T": T} for g, i, x in zip(("gate1", "gate2"), (104, 105), d["down"])}
if flip:
    from coupling_spectrum import inflow
    f = json.load(open(flip + "/exchange.json")); v = [S[i][1] - S[i][0] for i in (104, 105)]; n = [np.array([x[1], -x[0]]) / np.hypot(*x) * (-1 if x[0] < 0 else 1) for x in v]; assert all(x[1] < 0 for x in n)
    parts, info = inflow(flip + "/run.log", f["skip"], d["down"], f["energy"], [np.hypot(*x) for x in v], n); gas = dict(zip(gas, parts))
    print("D2 coming down: hot share %s, energy share of it %s, T of the cold part %s K; parts %s" % (*info.T[:2].round(3), info[:, 2].round(), [[(round(x["T"]), "%.1e" % x["n"]) for x in p] for p in parts]))
tot = sum(d["made"]) + sum(d["down"]); print("EIRENE with collisions: out / in %s, +- %s (scatter only)" % ((np.array(d["out"]) / tot).round(4), (np.array(d["err"]) / tot).round(4)))
s = None
for rate in (0, dvm.RATE_EIRENE):
    s = dvm.solve(geo, size, gas, rate=rate, D=int(os.environ.get("D", 48)), S=int(os.environ.get("S", 20)), mesh=s and s["mesh"], accelerate=rate > 0, released=released, tol=1e-6, T_max=max(T, 1000.), prandtl=pr); E = [float((g["flux"] * g["energy"]).sum() / g["flux"].sum() / 1.602e-19) for g in s["gates"].values()]
    print("T %5.0f K, %-14s out / in %s, mean energy going up %s eV" % (T, "collisions" if rate else "no collisions", (np.array(list(s["fractions"].values()))).round(4), np.round(E, 4)))
