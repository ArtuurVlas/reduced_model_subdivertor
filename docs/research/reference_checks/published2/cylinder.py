"""Gas at Mach 5 against a square cylinder (1 x 1) whose wall is as cold as the gas far away; Kn 0.13, argon with viscosity ~ T^0.81. Before the front face the gas is heated 8.8 times and compressed 25 times.
References (cylinder.npz, read_cylinder.py; references2.toml [su]): Su et al., arXiv 1901.01865 (Boltzmann equation) and in the same figures DSMC of Chen et al. 2017 (another group): density, temperature, velocity along
the line to the stagnation point, normal and shear stress along the surface. Domain as theirs: -2.45 to 8 along the flow, 5.5 to each side of the cylinder; what comes in over its edge is the free stream. No symmetry plane in our solver: both halves.
Kn = sqrt(pi) / 2 / delta at the free stream. Model "groups": ES-BGK with temperature groups; its hot groups always have the cross section of real D2 (viscosity about ~ T^0.72, not 0.81): density scaled to the same rarefaction in the free stream.
BGK and Shakhov: Newton's method stops at about 0.95 of the full speed, whatever the steps; only ES-BGK has a solution.
Arguments: model [m, even] [D] [S] [eirene]. Run from the root: python3 docs/research/reference_checks/published2/cylinder.py Shakhov 12 96"""
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "published"))
from common import K_B, M_D2, MODELS, RATE, T1, V1, Grid, density, dvm, groups, join, law, line  # noqa: E402
from collisions.gas import rate_d2  # noqa: E402

KN, SPEED = .13, 5 * np.sqrt(5 / 6)


def run(model, m=12, D=96, S=None, omega=.81, factor=1.0, tol=1e-4):
    delta = np.sqrt(np.pi) / 2 / KN
    xs = join(line(-2.45, -.5, 2 * m, 1, .12), line(-.5, .5, m, .3, .3), line(.5, 8, 3 * m // 2, .1, 1))
    ys = join(line(-6, -.5, 5 * m // 4, 1, .1), line(-.5, .5, m, .3, .3), line(.5, 6, 5 * m // 4, .1, 1))
    g = Grid(xs, ys, lambda x, y: not (abs(x) < .5 and abs(y) < .5), lambda x, y, nx, ny: ("wall", "wall") if max(abs(x), abs(y)) < .6 else ("gate", "gate"), D)
    scale = RATE / rate_d2(T1) if model == "groups" else 1.0
    n = density(delta * factor)
    gas = {"gate": {"n": n * scale, "T": T1, "V": np.array([SPEED * V1, 0, 0])}}
    if model == "groups":
        s = groups.solve(None, None, gas, rate=lambda T: law(omega)(T) / scale, zeta_pump=1.0, D=D, S=S, mesh=g.mesh, T_wall=T1, tol=1e-4)
        c = s["cold"]
        s = {**s, "q": None, "stress": None, "sweeps": s["passes"]}
    else:
        s, part, step = None, 0, .1                                 # behind the cylinder the collisionless flow is empty: no start for the solver. So first slower gas, up to the full speed in steps that are halved when Newton's method fails
        while part < 1:
            new = min(part + step, 1)
            gas["gate"]["V"] = np.array([new * SPEED * V1, 0, 0])
            try:
                s = dvm.solve(None, None, gas, rate=law(omega), absorbance={"gate": 1.0}, D=D, S=S or 32, mesh=g.mesh, tol=tol if new == 1 else 1e-3, start=s, T_wall=T1, T_max=T1 * 10, prandtl=MODELS[model]["prandtl"], es=MODELS[model].get("es", False))
                part = new
            except RuntimeError:
                step /= 2
                if step < .004:
                    raise
    return dict(grid=g, s=s, n=n * scale)


def compare(r):
    g, s, ref = r["grid"], r["s"], np.load(HERE / "cylinder.npz")
    a, k = g.mesh.area, g.first
    cell = lambda f: np.where(g.mask, (f[k] * a[k] + f[k + 1] * a[k + 1]) / (a[k] + a[k + 1]), np.nan)
    N, U, V, E = cell(s["n"]), cell(s["n"] * s["u"][:, 0]), cell(s["n"] * s["u"][:, 1]), cell(s["n"] * (s["T"] + M_D2 / (3 * K_B) * (s["u"]**2).sum(1)))
    xc, yc = (g.xs[1:] + g.xs[:-1]) / 2, (g.ys[1:] + g.ys[:-1]) / 2
    j = len(yc) // 2
    front = xc < -.5
    mid = lambda f: (f[j - 1, front] + f[j, front]) / 2                       # an even number of rows: the two at the axis
    n, u, e = mid(N), mid(U) / mid(N), mid(E) / mid(N)
    T = e - M_D2 / (3 * K_B) * u**2
    mine, x = dict(T=T / T1, u=u / V1, rho=n / r["n"]), xc[front]
    out, shown = {}, {}
    for who in ("boltzmann", "dsmc"):
        for q, y in mine.items():
            d, v = ref[f"{q}_{who}"].T
            keep = (d > x[0]) & (d < min(x[-1], -.52))                            # up to the outermost cell; the last points of the density run off the figure
            b = np.interp(d[keep], x, np.log(y) if q == "rho" else y)
            b = b - np.log(v[keep]) if q == "rho" else b - v[keep]                     # density over a factor 20: difference of its logarithm
            scale = 1 if q == "rho" else np.ptp(v)
            out.setdefault(who, {})[q] = [round(100 * float(np.sqrt((b**2).mean()) / scale), 2), round(100 * float(np.abs(b).max() / scale), 2)]
    rise = lambda x, y, level: float(np.interp(level, y[:np.argmax(y) + 1], x[:np.argmax(y) + 1]))
    d, v = ref["T_boltzmann"].T
    shown.update(T_peak=round(float(mine["T"].max()), 4), T_peak_reference=round(float(v.max()), 4), x_at_T3=round(rise(x, mine["T"], 3.0), 4), x_at_T3_reference=round(rise(d, v, 3.0), 4))
    if s["stress"] is not None:
        c, u = s["stress"], s["u"]
        p0 = r["n"] * K_B * T1
        P = [cell(c[:, i]) * M_D2 / p0 for i in (0, 1, 2)]                          # at the wall nothing flows through it: m int v v f is the stress, its tangential flow part included as in the momentum the wall takes
        I, J = np.flatnonzero(abs(xc) < .5), np.flatnonzero(abs(yc) < .5)
        def wall(f, axis, side, along):
            c = (xc, yc)[axis]
            i = np.searchsorted(c, .5 * side) - (side < 0)
            w = (.5 * side - c[i]) / (c[i + side] - c[i])
            A, B = ((f[along, i], f[along, i + side]) if axis == 0 else (f[i, along], f[i + side, along]))
            return A + w * (B - A)
        half = lambda f, sign=1: (f[len(f) // 2:] + sign * f[:len(f) // 2][::-1]) / 2
        up, y = J[len(J) // 2:], yc[J][len(J) // 2:]
        top = lambda f, sign=1: (wall(f, 1, 1, I) + sign * wall(f, 1, -1, I)) / 2
        dist = np.concatenate([y, .5 + xc[I] + .5, (1.5 + .5 - y)[::-1]])
        mine = dict(Pn=np.concatenate([half(wall(P[0], 0, -1, J)), top(P[2]), half(wall(P[0], 0, 1, J))[::-1]]), Pt=np.concatenate([half(wall(P[1], 0, -1, J), -1), top(P[1], -1), half(wall(P[1], 0, 1, J), -1)[::-1]]))
        face = np.digitize(dist, (.5, 1.5))
        for who in ("boltzmann", "dsmc"):
            for q, y in mine.items():
                d, v = ref[f"{q}_{who}"].T
                b = np.empty(len(d))
                f = np.digitize(d, (.5, 1.5))
                for i in range(3):
                    b[f == i] = np.interp(d[f == i], dist[face == i], np.abs(y[face == i]) if q == "Pt" else y[face == i])
                b -= np.abs(v) if q == "Pt" else v
                for i, nm in enumerate(("front", "side")):
                    out[who][f"{q}_{nm}"] = [round(100 * float(b[f == i].mean() / np.abs(v[f == i]).mean()), 2), round(100 * float(np.sqrt((b[f == i]**2).mean()) / np.abs(v).max()), 2)]          # mean difference of that face; rms in % of the largest value
    return shown, out


if __name__ == "__main__":
    model = sys.argv[1]
    m, D = (int(v) for v in (sys.argv[2:4] or (12, 96)))
    S = int(sys.argv[4]) if len(sys.argv) > 4 and sys.argv[4] != "-" else None
    e = "eirene" in sys.argv[5:]
    t = time.time()
    r = run(model, m, D, S, *((1.0, 1.37) if e else ()))
    shown, d = compare(r)
    print(json.dumps(dict(case="cylinder", model=model + (" eirene" if e else ""), m=m, D=D, S=len(r["s"]["gates"]["gate"]["speed"]), cells=r["grid"].mesh.K, sweeps=r["s"]["sweeps"], balance=round(float(r["s"]["balance"]), 6), seconds=round(time.time() - t, 1), **shown, rms_and_max_percent=d)), flush=True)
