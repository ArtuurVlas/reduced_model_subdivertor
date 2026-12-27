"""real10_none (run10 with frozen plasma, no collisions between neutrals) with straight flights in a torus or in a straight channel: how much of the difference between EIRENE and collisions/atoms.py
is the straight geometry? All fluxes in are those of EIRENE, coming down with the cosine law; walls, plates and pump as run10_atoms.py. As a channel it must give what atoms.py gives.
Usage: python3 run10_torus.py <particles> [seed]   (reads <OUT>/real10_none.json of run10_atoms.py)"""
import json, os, sys
import numpy as np
W = os.path.abspath(os.path.dirname(os.path.abspath(__file__)) + "/../../.."); sys.path[:0] = [W]
from collisions.atoms import EV, M_D, M_D2
from radiosity.constants import K_B
from radiosity.geometry import load_geometry
geo = load_geometry(W + "/geometries/jt60sa_subdivertor_run10_plates.toml"); d = json.load(open("/scratch/leuven/380/vsc38070/claude_keep/atoms/run10/real10_none.json")); N, rng = int(float(sys.argv[1])), np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
c = geo["corners"]; p, q, name = [c], [np.roll(c, -1, 0)], [*geo["edge_segment"]]
for x in geo["plates"]: p.append(x["points"][:-1]); q.append(x["points"][1:]); name += [x["name"]] * (len(x["points"]) - 1)
p, q, name = np.concatenate(p), np.concatenate(q), np.array(name); t = q - p; long = np.hypot(*t.T); t /= long[:, None]; nor = np.stack([-t[:, 1], t[:, 0]], 1)          # into the gas; plates: to their front
G1, G2, PUMP, P74 = (int(np.flatnonzero(name == x)[0]) for x in ("gate1", "gate2", "pump_plate", "plate74")); a, b = p[P74], q[P74]
above = lambda x: (nor[P74] * (x - a)).sum(1) > 0


def cosine(e, side):
    """directions (R, Z, toroidal) from edge e, on the side of its normal (1) or the other (-1)"""
    s, f = rng.random(len(e)), 2 * np.pi * rng.random(len(e)); n, r = np.sqrt(1 - s) * side, np.sqrt(s); return np.column_stack([nor[e] * n[:, None] + t[e] * (r * np.cos(f))[:, None], r * np.sin(f)])


def fly(x, v, e, torus):
    """first edge hit, length of the flight, place and direction there. e: edge the flight starts from"""
    best, hit = np.full(len(x), np.inf), np.full(len(x), -1)
    for k in range(len(p)):
        n = nor[k]; c0, c1 = n[1] * (x[:, 1] - p[k, 1]) - n[0] * p[k, 0], n[1] * v[:, 1]; roots = []          # n_R r(s) + c0 + c1 s = 0, r(s) = |(R + v_R s, v_t s)|
        with np.errstate(all="ignore"):
            if not torus: roots = [-(c0 + n[0] * x[:, 0]) / (c1 + n[0] * v[:, 0])]
            elif abs(n[0]) < 1e-9: roots = [-c0 / c1]
            else:
                A, B, C = n[0]**2 * (v[:, 0]**2 + v[:, 2]**2) - c1**2, n[0]**2 * x[:, 0] * v[:, 0] - c0 * c1, n[0]**2 * x[:, 0]**2 - c0**2; D = np.sqrt(B * B - A * C); z = -(B + np.where(B > 0, D, -D)); roots = [z / A, C / z]
            for s in roots:
                r = np.hypot(x[:, 0] + v[:, 0] * s, v[:, 2] * s) if torus else x[:, 0] + v[:, 0] * s; y = np.column_stack([r, x[:, 1] + v[:, 1] * s]) - p[k]
                ok = (s > np.where(e == k, 1e-6, 1e-12)) & (abs(y @ n) < 1e-7) & (y @ t[k] > -1e-9) & (y @ t[k] < long[k] + 1e-9) & (s < best); best[ok], hit[ok] = s[ok], k
    X = x[:, 0] + v[:, 0] * best; Y = v[:, 2] * best if torus else 0 * X; r = np.hypot(X, Y)
    w = np.column_stack([(X * v[:, 0] + Y * v[:, 2]) / r, v[:, 1], (X * v[:, 2] - Y * v[:, 0]) / r]) if torus else v
    return hit, best, np.column_stack([r, x[:, 1] + v[:, 1] * best]), w


def run(torus):
    ring = lambda k: np.pi * (p[k, 0] + q[k, 0]); flux = np.array([*d["down_D"], *(2 * np.array(d["down_D2"]))]) / (1 if torus else np.array([ring(G1), ring(G2)] * 2)); flux /= flux.sum()       # nuclei; every particle followed stands for as many nuclei
    k = rng.choice(4, N, p=flux); e = np.array([G1, G2, G1, G2])[k]; D = k < 2; s = rng.random(N); z = p[e, 0] / (q[e, 0] - p[e, 0])
    if torus: s = np.sqrt(z**2 + s * ((z + 1)**2 - z**2)) * np.sign(z) - z                  # evenly over the area of the ring
    x = p[e] + s[:, None] * (q - p)[e]; v = cosine(e, np.ones(N)); E = rng.gamma(2, 1, N) * np.array([*d["E_D"], *d["E_D2"]])[k] / 2; lost = 0
    out = {g: {"pump": 0, "gate1": 0, "gate2": 0} for g in "DM"}; turned = dict(wall=0, plate74=0, pump=0); place = []; stay = {(g, u): 0. for g in "DM" for u in (True, False)}
    while len(x):
        up = above(x + 1e-6 * v[:, :2]); h, l, x, v = fly(x, v, e, torus); lost += (h < 0).sum(); speed = np.sqrt(2 * E * EV / np.where(D, M_D, M_D2))
        for g, m in (("D", D), ("M", ~D)):
            for u in (True, False): stay[g, u] += (np.where(m, 1, .5) * l / speed)[m & (up == u) & (h >= 0)].sum()
        front = (v[:, :2] * nor[h]).sum(1) < 0; r = rng.random(len(x)); through = (h == P74) & (r < .5) | (h == PUMP) & ~front; gone = (h == G1) | (h == G2) | (h == PUMP) & front & (r < .05)
        for g, m in (("D", D), ("M", ~D)):
            for o, i in (("pump", PUMP), ("gate1", G1), ("gate2", G2)): out[g][o] += (gone & m & (h == i)).sum()
        wall = ~through & ~gone; fast = wall & D & (E > .1) & (rng.random(len(x)) < .1); stick = wall & D & ~fast
        for o, m in (("plate74", h == P74), ("pump", h == PUMP)): turned[o] += (stick & m).sum()
        m = stick & (h != P74) & (h != PUMP); turned["wall"] += m.sum(); place.append(x[m]); E = np.where(fast, .1 * E, np.where(wall & ~fast, rng.gamma(2, 1, len(x)) * K_B * 812 / EV, E)); D = D & ~stick
        v[wall] = cosine(h[wall], np.where(front, 1, -1)[wall]); keep = ~gone & (h >= 0); x, v, E, D, e = x[keep], v[keep], E[keep], D[keep], h[keep]
    f = lambda o, m: o / N * (1 if torus else m); inn = 1 if torus else (flux * np.array([ring(G1), ring(G2)] * 2)).sum(); R = {"pump": ring(PUMP) / inn, "gate1": ring(G1) / inn, "gate2": ring(G2) / inn, "plate74": ring(P74) / inn, "wall": np.nan}
    row = [f(out["D"][o] + out["M"][o], R[o]) for o in ("pump", "gate1", "gate2")] + [f(out["D"][o], R[o]) for o in ("pump", "gate1", "gate2")] + [f(turned[o], R[o]) for o in ("plate74", "pump")]
    return np.array(row), np.array([stay[k] for k in stay]) / N, lost / N, np.concatenate(place)


names = "pumped,up gate 1,up gate 2,D pumped,D up gate 1,D up gate 2,turned at plate 74,turned at pump".split(","); into = sum(d["down_D"]) + 2 * sum(d["down_D2"]); J = lambda k, i, m=1: m * np.atleast_1d(d[k])[i] / into
E_ = np.array([J("pumped_D", 0) + J("pumped_D2", 0, 2), *(J("up_D", i) + J("up_D2", i, 2) for i in (0, 1)), J("pumped_D", 0), J("up_D", 0), J("up_D", 1), d["turned"][1] / into, d["turned"][2] / into])
(C, sc, lc, _), (T, st, lt, where) = run(False), run(True); print("lost: channel %.1e, torus %.1e" % (lc, lt)); err = lambda y: np.sqrt(y / N)
print("%-20s %-20s %-20s %-9s torus / channel  torus / EIRENE" % ("share of nuclei in", "channel", "torus", "EIRENE"))
for n, x, y, z in zip(names, C, T, E_): print("%-20s %.5f +- %.5f  %.5f +- %.5f  %.5f   %+6.1f %%        %+6.1f %%" % (n, x, err(x), y, err(y), z, 100 * (y / x - 1), 100 * (y / z - 1)))
print("time spent, torus / channel at the same number of nuclei in:  D above 74 %+.1f %%, below %+.1f %%, D2 above %+.1f %%, below %+.1f %%" % tuple(100 * (st / sc - 1)))
# where D turns into D2, walls only: numbers of EIRENE's surfaces
S = {z["ILIM"]: np.array([z["P1"][:2], z["P2"][:2]]) / 100 for z in json.load(open("/scratch/leuven/380/vsc38070/coupling_test/real10_none/eirene_add_surfaces.input.json"))["ADDITIONAL_SURFACES"]["SURFACES"]}; A = json.load(open("/scratch/leuven/380/vsc38070/coupling_test/real10_none/alone.json"))
made = {i: 2 * m / into for i, m in zip(A["walls"], A["made"]) if i not in (74, 103)}; I = np.array([*made]); u, v = np.array([S[i][0] for i in I]), np.array([S[i][1] for i in I]); f = np.clip(((where[:, None] - u) * (v - u)).sum(2) / ((v - u)**2).sum(1), 0, 1); hit = I[np.linalg.norm(where[:, None] - u - f[..., None] * (v - u), axis=2).argmin(1)]
print("D turned into D2 at walls, share of nuclei in: torus with cosine law | EIRENE")
for n, g in (("beside gate 2 (39-41, 101, 102)", (39, 40, 41, 101, 102)), ("beside gate 1 (80, 81, 89, 90)", (80, 81, 89, 90)), ("rest above plate 74", (*range(42, 51), *range(75, 80), *range(91, 101))), ("below plate 74", range(51, 74))):
    x, y = np.isin(hit, [*g]).sum() / N, sum(made.get(i, 0) for i in g); print("   %-34s %.4f | %.4f  %+.1f %%" % (n, x, y, 100 * (x / y - 1)))
