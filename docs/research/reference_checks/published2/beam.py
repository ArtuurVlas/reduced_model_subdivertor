"""Solid hot bar (4 x 2, 500 K; the paper says "beam", it is not a gas beam) in a cold closed box (10 x 8, 300 K), 1 from its left and lower wall; argon, viscosity ~ T^0.81 (also ^0.5, ^1). Normal stress and heat flux along the surface of the bar, force on it and heat from it.
References (beam.npz, read_beam.py; references2.toml [su]): Su et al., arXiv 1901.01865: Boltzmann equation; the DSMC of Zhu & Guo 2017 (another group) in the same figure, for the surface at Kn 0.13, 1.30, 12.96.
Kn = sqrt(pi) / 2 / delta, with the unit of length and T0 = 400 K. The text of the paper has the two temperatures the other way round (beam 300 K in a box of 500 K), its figures of the temperature and the sign of the heat have the beam hot;
the level of the normal stress tells the same: 0.88 n0 k T0 needs a mean temperature near 350 K.
Closed box as in thermal_cavity.py: one panel of the box wall is an open gate at the wall temperature, inflow scaled to the mean density.
Values at the surface: straight line through the two layers of cells next to it. Units n0 k T0 and that times v0 = sqrt(2 k T0 / m).
eirene: BGK with the rate raised by EIRENE's factor at the real temperature (common.law_eirene; before 2026-12-27 a constant rate, 1.37 times too high at 400 K).
Arguments: case (Kn_exponent: 0.13_0.81, 2_1.0, ...) model [m cells per unit near the beam] [D] [S] [eirene]. Run from the root: python3 docs/research/reference_checks/published2/beam.py 1.30_0.81 Shakhov 8 48"""
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "published"))
from common import K_B, M_D2, MODELS, T1, V1, Grid, density, dvm, join, law, law_eirene, line  # noqa: E402

COLD, HOT = T1 * 300 / 400, T1 * 500 / 400


def run(case, model, m=8, D=48, S=None, eirene=False, tol=1e-6):
    kn, w = (float(v) for v in case.split("_"))
    rate = law_eirene(w, 400.0) if eirene else law(w)
    delta = np.sqrt(np.pi) / 2 / kn
    xs = join(line(0, 1, m, .5, .5), line(1, 5, 5 * m // 2, .4, .4), line(5, 10, 2 * m, .2, 1))
    ys = join(line(0, 1, m, .5, .5), line(1, 3, 3 * m // 2, .4, .4), line(3, 8, 2 * m, .2, 1))
    xg = (xs[-1] + xs[-2]) / 2
    def name(x, y, nx, ny):
        if 0 < x < 10 and 0 < y < 8:
            return "wall", "hot"
        return ("gate" if ny > 0 and x == xg else "wall"), "cold"
    g = Grid(xs, ys, lambda x, y: not (1 < x < 5 and 1 < y < 3), name, D)
    target = density(delta)
    n, s = target * 1.17, None
    for it in range(8):
        solve = lambda start: dvm.solve(None, None, {"gate": {"n": n, "T": COLD}}, rate=rate, absorbance={"gate": 1.0}, D=D, S=S, mesh=g.mesh, start=start, tol=tol, T_wall={"cold": COLD, "hot": HOT}, T_max=HOT, prandtl=MODELS[model]["prandtl"],
                                        es=MODELS[model].get("es", False), accelerate=delta > .3)
        try:
            s = solve(s)
        except RuntimeError:
            s = solve(None)
        mean = np.average(s["n"], weights=g.mesh.area) / target
        if abs(mean - 1) < 2e-5:
            break
        n /= mean
    return dict(grid=g, s=s, target=target, mean=mean, rounds=it + 1)


def surface(r):
    """Along the beam from the upper left corner: down the left side, along the bottom, up the right side, back along the top. (distance, width, normal stress, shear stress, heat flux into the gas, |heat flux|, side)."""
    g, s = r["grid"], r["s"]
    a, k, u, p0 = g.mesh.area, g.first, s["u"], r["target"] * K_B * T1
    cell = lambda f: (f[k] * a[k] + f[k + 1] * a[k + 1]) / (a[k] + a[k + 1])
    P = [cell(s["stress"][:, i] - s["n"] * u[:, j] * u[:, l]) * M_D2 / p0 for i, j, l in ((0, 0, 0), (1, 0, 1), (2, 1, 1))]
    Q = [cell(s["q"][:, i]) / (p0 * V1) for i in (0, 1)]
    xc, yc = (g.xs[1:] + g.xs[:-1]) / 2, (g.ys[1:] + g.ys[:-1]) / 2
    I, J = np.flatnonzero((xc > 1) & (xc < 5)), np.flatnonzero((yc > 1) & (yc < 3))
    out = []
    for side, (at, normal, along) in enumerate(((1, 0, J[::-1]), (1, 1, I), (5, 0, J), (3, 1, I[::-1]))):
        c, sign = (xc, yc)[normal], (-1, -1, 1, 1)[side]
        near = np.searchsorted(c, at) - (sign < 0)
        w = (at - c[near]) / (c[near + sign] - c[near])
        wall = lambda f: (lambda A, B: A + w * (B - A))(*((f[along, near], f[along, near + sign]) if normal == 0 else (f[near, along], f[near + sign, along])))
        t = (yc, xc)[normal][along]
        e = np.diff((g.ys, g.xs)[normal])[along]
        d = (3 - t, 2 + t - 1, 6 + t - 1, 8 + 5 - t)[side]
        q = [wall(f) for f in Q]
        out.append(np.array([d, e, wall(P[2 * normal]), wall(P[1]), sign * q[normal], np.hypot(*q), np.full(len(d), side)]))
    return np.concatenate(out, 1)


def totals(f):
    """Force on the beam (minus the integral of stress times outward normal) and heat into the gas."""
    d, e, p, t, q, _, side = f
    I = lambda v, k: float((v * e)[side == k].sum())
    return -(I(p, 2) - I(p, 0) + I(t, 3) - I(t, 1)), -(I(p, 3) - I(p, 1) + I(t, 2) - I(t, 0)), float((q * e).sum())


def compare(r, case):
    kn, w = case.split("_")
    f, ref, out = surface(r), np.load(HERE / "beam.npz"), {}
    F = dict(zip(("force_x", "force_y", "heat"), totals(f)))
    out["totals"] = {k: round(v, 6) for k, v in F.items()}
    key = {"0.81": "081", "0.5": "05", "1.0": "10"}[w]
    a = ref[f"force_x_{key}"]
    if np.abs(a[:, 0] / float(kn) - 1).min() < .01:
        i = np.argmin(np.abs(a[:, 0] - float(kn)))
        out["reference"] = {k: round(float(ref[f"{k}_{key}"][i, 1]), 5) for k in F}
        out["percent"] = {k: round(100 * (F[k] / float(ref[f"{k}_{key}"][i, 1]) - 1), 2) for k in F}
    if w == "0.81" and kn in ("0.13", "1.30", "12.96"):
        for who in ("boltzmann", "dsmc"):
            for q, row in (("P", 2), ("Q", 5)):
                d, v = ref[f"surface_{q}_{kn.replace('.', '')}_{who}"].T
                b = np.empty(len(d))
                near = np.minimum.reduce([np.abs(d - c) for c in (0, 2, 6, 8, 12)])
                side = np.digitize(d, (2, 6, 8))
                for k in range(4):
                    m = f[6] == k
                    b[side == k] = np.interp(d[side == k], f[0, m], f[row, m])
                b = b - v
                scale = v.max() - v.min() if q == "P" else v.max()                         # stress: of its variation along the beam, the level is set by the mean density
                out.setdefault("surface " + who, {})[q] = [round(100 * float(np.sqrt((b**2).mean()) / scale), 2), round(100 * float(np.abs(b).max() / scale), 2), round(100 * float(np.sqrt((b[near > .2]**2).mean()) / scale), 2)]
                if q == "P":
                    out["surface " + who]["P_level"] = round(100 * float(b.mean() / v.mean()), 3)
    return out


if __name__ == "__main__":
    case, model = sys.argv[1:3]
    m, D = (int(v) for v in (sys.argv[3:5] or (8, 48)))
    S = int(sys.argv[5]) if len(sys.argv) > 5 and sys.argv[5] != "-" else None
    e = "eirene" in sys.argv[6:]
    t = time.time()
    r = run(case, model, m, D, S, e)
    print(json.dumps(dict(case=case, model=model + (" eirene" if e else ""), m=m, D=D, S=len(r["s"]["gates"]["gate"]["speed"]), cells=r["grid"].mesh.K, rounds=r["rounds"], mean=round(float(r["mean"]), 6), sweeps=r["s"]["sweeps"], seconds=round(time.time() - t, 1), **compare(r, case))), flush=True)
