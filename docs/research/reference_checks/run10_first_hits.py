"""How much of the difference with EIRENE comes from the hand-over at the gates? Without collisions what happens after the first wall hit is a fixed table (view factors), whatever the direction before.
In a round of the loop EIRENE takes D2 out at its first hit below the gates, so its count per surface (fort.44) holds the true place and direction of the D2 coming down. Compared, per D2 made or coming down:
  a) table x first hits counted by EIRENE   b) our solver without collisions: D2 enters evenly along the gate, cosine around straight down; D2 made at a wall even along that surface.
b - a is the error of the hand-over (free flight).
With COLL=1 also with collisions after the first hit: our solver gets the first hits as gas set free at the walls, those counted (c) and those assumed (d). The first flight itself is then missing as a partner for
collisions in both, so only the difference d - c counts. Pump plate closed at its ends here. Usage: run10_first_hits.py <case loop_coll> <iterations to leave out>   (env.sh)"""
import glob, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.abspath(HERE + "/../../.."); case, skip = os.path.abspath(sys.argv[1]), int(sys.argv[2]); os.chdir(HERE); sys.argv = sys.argv[:1]
exec(open("noise.py").read().split('K=["30"')[0])
sys.path[:0] = [W, HERE]
from collisions.coupling import SUBDIVERTOR, match, read_surfaces
from radiosity.geometry import load_geometry
from radiosity.solver import run_model
S = read_surfaces(R + "shielded_kn2p5_nocoll/eirene_add_surfaces.input.json", [*SUBDIVERTOR, 103]); inner = [*range(39, 55), *range(69, 74), *range(75, 82), *range(89, 103)]; pocket = [*range(55, 69)]
m = run_model(.007, .05, {g: [{"n": 1e19, "T": 300., "V": np.zeros(3)}] for g in ("gate1", "gate2")}, geometry=load_geometry(W + "/geometries/jt60sa_subdivertor_run10.toml")); P, F, L, z = m["panels"], m["F"], m["panels"]["length"], m["zeta"]; lab = P["label"]
q = match(P, {k: v for k, v in S.items() if k not in pocket}, far=.03); q[lab == "pump"] = 103
mid = (P["p0"] + P["p1"]) / 2; gap = (lab == "wall") & ((np.hypot(*(mid - [2.1318, -2.7398]).T) < .006) | ((mid[:, 0] > 2.354) & (mid[:, 0] < 2.365) & (mid[:, 1] < -2.965)))
table = np.linalg.solve((np.eye(len(z)) - F.T * (1 - z)).T, np.stack([np.where(lab == o, z, 0.) for o in ("pump", "gate1", "gate2")], 1))          # from an arrival at a panel to pump, gate 1, gate 2
def put(values):      # per surface -> per panel, even; what is behind the plate at the gaps
    out = np.zeros(len(L))
    for i, v in values.items():
        k = gap if i in pocket else q == i; assert k.any(), i; out[k] += v * L[k] / L[k].sum()
    return out
a, b, places = [], [], []
for f in sorted(glob.glob(case + "/snap/fort.44.*"))[skip:]:
    e = {k.replace(" ", ""): np.asarray(v, float) for k, v in read_eirene_data_fields(f).items() if k.startswith("wld")}; t = lambda n: sum(e["%s(%d)" % (n, s)] for s in range(1, 10))
    hit, made, down, own = t("wldnm"), t("wldrm"), t("wldnm")[[103, 104]], -t("wldrm")[[103, 104]]; walls = [*inner, *pocket, 103]
    free = put({i: made[i - 1] for i in walls}); source = free.sum() + down.sum(); true = put({i: hit[i - 1] for i in walls}); enter = put({104: down[0], 105: down[1]})
    x = true @ table; x[1:] += own; a.append(x / source); model = F.T @ (free + enter); b.append(model @ table / source)
    TRUE, MODEL, OWN, SRC = [u + v for u, v in zip((TRUE, MODEL, OWN, SRC), (true, model, own, source))] if places else (true, model, own, source)
    if not places: print("counted: first hits + straight up again = %.4f of the source" % ((true.sum() + own.sum()) / source))
    near = F.T @ free; g = lambda v, s: sum(v[q == i].sum() for i in s); parts = {"inner wall 39-54": range(39, 55), "pump and gaps": [103], "outer wall 69-81": [*range(69, 74), *range(75, 82)], "dome next to gate 1 (89-91)": range(89, 92), "dome 92-98": range(92, 99), "dome next to gate 2 (99-102)": range(99, 103)}
    places.append([[g(true - near, s) / down.sum(), g(F.T @ enter, s) / down.sum()] for s in parts.values()] + [[(own - near[lab == "gate1"].sum() * np.array([1, 0]) - near[lab == "gate2"].sum() * np.array([0, 1])).sum() / down.sum(), g(F.T @ enter, (104, 105)) / down.sum()]])
a, b = np.array(a), np.array(b); se = lambda x: x.std(0, ddof=1) / len(x)**.5 if len(x) > 1 else 0 * x[0]
print("a) counted first hits x table      pumped %.4f, up %.4f %.4f  +- %s" % (*a.mean(0), se(a).round(4))); print("b) even and cosine, free flight    pumped %.4f, up %.4f %.4f" % tuple(b.mean(0)))
print("b / a - 1 [%%]: %s +- %s" % ((100 * (b.mean(0) / a.mean(0) - 1)).round(2), (100 * se(b - a) / a.mean(0)).round(2)))
print("where the D2 coming down lands first (share: counted, assumed):"); [print("   %-30s %.3f  %.3f" % (n, *v)) for n, v in zip([*parts, "straight out of a gate again"], np.mean(places, 0))]
if os.environ.get("COLL"):
    from collisions import model
    X = float(open(case + "/rate.txt").read()); geo = load_geometry(W + "/geometries/jt60sa_subdivertor_run10.toml"); out = []
    for hits, direct in ((TRUE, OWN), (MODEL, (MODEL[lab == "gate1"].sum(), MODEL[lab == "gate2"].sum()))):
        hits = np.where((lab == "gate1") | (lab == "gate2"), 0., hits)
        def released(p):      # from the panels of the table to those of the solver
            mid2 = (p["p0"] + p["p1"]) / 2; k = (np.linalg.norm(mid[:, None] - mid2, axis=2) + 9 * (lab[:, None] != p["label"][None])).argmin(1); return X * np.bincount(k, hits * (1 - z), len(mid2)) / p["length"]
        s = model.solve(geo, .015, {g: [{"n": 1e6, "T": 812.}] for g in ("gate1", "gate2")}, collisions="eirene", D=48, S=28, T_max=5000., released=released, tol=1e-6, T_wall=812., zeta_pump=.05)
        r = np.array([*s["fractions"].values()]) * (hits * (1 - z)).sum(); r[0] += (hits * z).sum(); r[1:] += direct; out.append(r / SRC)
    print("c) counted hits, collisions after them  pumped %.4f, up %.4f %.4f" % tuple(out[0])); print("d) assumed hits, the same               pumped %.4f, up %.4f %.4f" % tuple(out[1])); print("d / c - 1 [%%]: %s" % (100 * (out[1] / out[0] - 1)).round(2))
