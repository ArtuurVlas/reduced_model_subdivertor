"""Flow over a backward-facing step at Kn 0.01, pressure ratio 2: whole fields against DSMC, the Boltzmann equation and a Shakhov solution (Boltzmann-SI; references.toml [step]).
Channel 5 H x H, step 0.5 H high up to x = 1.5 H. As in the DSMC the gas that enters is a Maxwellian with the given pressure and the local mean velocity; at the inlet at the wall temperature, at the outlet
at the local temperature. Velocity and temperature next to the openings are iterated, one gate per panel.
Arguments: model [m] [D] [S] [eirene] [factor]; m = cells over H. Run from the root: python3 docs/research/reference_checks/published/step.py BGK 40 24"""
import json
import sys
import time

import numpy as np

from common import HERE, K_B, MODELS, T1, V1, Grid, density, dvm, join, law, line

DELTA = .7308 / .01                      # Kn 0.01 with the VHS free path, omega 0.74: free path = 0.7308 viscosity v / p


def grid(m, D):
    a = round(.6 * m)
    xs = join(line(0, 1.5, round(1.4 * m), .6, .25), line(1.5, 5, round(2.8 * m), .15, .6))
    ys = join(line(0, .5, a, .3, .3), line(.5, 1, a, .3, .3))

    def name(x, y, nx, ny):
        if x == 0 or x == xs[-1]:
            return (f"gate{'in' if x == 0 else 'out'} {y:.9f}",) * 2
        return "wall", "wall"
    return Grid(xs, ys, lambda x, y: x > 1.5 or y > .5, name, D)


def run(model, m=40, D=24, S=None, omega=.74, factor=1.0, goal=2e-4, g=None, tol=1e-6):
    g = g or grid(m, D)
    n1, P = density(DELTA * factor), g.mesh.panels
    names = [l for l in dict.fromkeys(P["label"].tolist()) if l != "wall"]
    inlet = np.array([l.startswith("gatein") for l in names])
    y = np.array([float(l.split()[1]) for l in names])
    x = np.where(inlet, 1e-6, 5 - 1e-6)
    p = np.where(inlet, 1.0, .5)
    first = (np.where(inlet, .45 * 6 * (2 * y - 1).clip(0) * (2 - 2 * y), .5 * 6 * y * (1 - y)) / 1.5) * V1 / np.sqrt(2)
    z = np.array([first, 0 * first, 0 * first + T1])                         # ux, uy, T next to every gate panel
    unit, Z, G, s, sweeps = np.array([V1, V1, T1])[:, None], [], [], None, 0
    for it in range(40):
        s = dvm.solve(None, None, {l: {"n": n1 * p[i] * T1 / z[2, i], "T": z[2, i], "V": np.array([z[0, i], z[1, i], 0])} for i, l in enumerate(names)}, rate=law(omega), zeta_pump=1.0, D=D, S=S, mesh=g.mesh,
                      start=s, tol=tol, accelerate=True, prandtl=MODELS[model]["prandtl"], es=MODELS[model].get("es", False), T_max=1.5 * T1)
        sweeps += s["sweeps"]
        _, u, v, T = g.fields(s, x, y, T1)
        new = np.array([u, v, np.where(inlet, T1, T)])
        err = np.abs((new - z) / unit).max()
        if err < goal:
            break
        Z.append((z / unit).ravel()); G.append((new / unit).ravel())
        Z, G = Z[-6:], G[-6:]
        w = G[-1]
        if len(Z) > 1:
            F = np.array(G) - np.array(Z)
            c = np.linalg.lstsq((F[1:] - F[:-1]).T, F[-1], rcond=1e-8)[0]
            w = G[-1] - c @ (np.array(G)[1:] - np.array(G)[:-1])
        z = w.reshape(3, -1) * unit
        z[2] = np.clip(z[2], .8 * T1, 1.2 * T1)
    c = g.mesh.xy[g.mesh.tri].mean(1)
    k = c[:, 0] < 1.5
    flow = (s["n"] * s["u"][:, 0] * g.mesh.area)[k].sum() / 1.5 / (n1 * V1 / np.sqrt(2))
    return dict(grid=g, s=s, n1=n1, T0=T1, flow=flow, rounds=it + 1, error=err, sweeps=sweeps)


def fields(r):
    X, Y = np.meshgrid((np.arange(100) + .5) / 20, (np.arange(20) + .5) / 20)
    n, u, v, T = r["grid"].averages(r["s"], X, Y, 0 * X + .05, 0 * X + .05, r["T0"])
    return np.array([n / r["n1"], u / V1 * np.sqrt(2), v / V1 * np.sqrt(2), T / T1])


def difference(a, b):
    """rms difference of a from b in percent of the rms of b (temperature: of T - T_w), and largest difference in percent of the largest value; 0.15 H at both ends left out as on the page of the data."""
    x = (np.arange(100) + .5) / 20
    k = np.isfinite(b[0]) & (x > .15) & (x < 4.85)
    out = {}
    for i, q in enumerate(("rho", "ux", "uy", "T")):
        d, ref = (a[i] - b[i])[k], b[i][k] - (q == "T")
        out[q] = [round(100 * float(np.sqrt((d**2).mean() / (ref**2).mean())), 3), round(100 * float(np.abs(d).max() / np.abs(ref).max()), 3)]
    return out


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "eirene"]
    model, m, D = a[0], int((a[1:] or [40])[0]), int((a[2:] or [24])[0])
    S = int(a[3]) if len(a) > 3 and a[3] != "-" else None
    factor, omega = float(a[4]) if len(a) > 4 else 1.0, 1.0 if "eirene" in sys.argv else .74
    t = time.time()
    r = run(model, m, D, S, omega, factor)
    ref, got = np.load(HERE / "step.npz"), fields(r)
    print(json.dumps(dict(model=model, m=m, D=D, S=len(next(iter(r["s"]["gates"].values()))["speed"]), omega=omega, factor=factor, flow=round(float(r["flow"]), 6), rounds=r["rounds"], error=float("%.1e" % r["error"]), cells=r["s"]["mesh"].K, sweeps=r["sweeps"],
                          balance=round(float(r["s"]["balance"]), 6), against={w: difference(got, ref[w].astype(float)) for w in ("dsmc", "fsm", "shk")}, seconds=round(time.time() - t, 1))), flush=True)
