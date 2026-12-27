"""Slit and plane channels of finite length between a gas and vacuum: mass flow against DSMC of hard spheres (Sazhin 2008, 2009; references.toml [slit], [vacuum_channel]), and without collisions against the exact value.
Reservoirs as in the slit paper: size L upstream, downstream and sideways. The vacuum side sends in VOID times the upstream density; that flow is taken out of the result.
With the word chain: extrapolated from 0.03 and 0.01 instead.
Arguments: length/height (0 = slit) delta model [m] [L] [D] [S] [eirene] [factor]; m = cells across the opening. delta 0 = without collisions.
Run from the root: python3 docs/research/reference_checks/published/into_vacuum.py 1 1 BGK 8 50 48"""
import json
import os
import sys
import time

import numpy as np

from common import HERE, MODELS, T1, V1, Grid, density, dvm, join, law, line

VOID = float(os.environ.get("VOID", 1e-3))


def growing(first, length, ratio=1.0):
    """Cell sizes that grow away from an edge: first, then each larger by a constant factor; their number follows from the growth per cell that a refined mesh halves."""
    n = 1
    while first * (ratio**n - 1) / (ratio - 1) < length:
        n += 1
    s = np.cumsum(first * ratio**np.arange(n))
    return np.concatenate([[0], s * length / s[-1]])


def grid(l, m, L, D):
    first, ratio = .4 / m, 1 + 2.0 / m                 # halving the cells also halves the growth: the meshes stay alike
    thick = max(l, 1e-6)
    out = growing(first, L, ratio)
    x = join(-out[::-1], line(0, thick, max(round(l * m * (1 if l < 3 else .6)), 1), .4 if l else 1, .4 if l else 1), thick + out)
    side = .5 + growing(first, L, ratio)
    y = join(-side[::-1], line(-.5, .5, m, .4, .4), side)

    def name(X, Y, nx, ny):
        if X == x[0] or (X < 0 and ny):
            return "gate1", "gate1"
        if X == x[-1] or (X > thick and ny):
            return "gate2", "gate2"
        return "wall", "wall"
    return Grid(x, y, lambda X, Y: X < 0 or X > thick or abs(Y) < .5, name, D)


def exact(l, n=400):
    """Transmission probability of a plane channel without collisions, diffuse walls: Clausing's integral equation for the walls, solved with Gauss points (Berman 1965 gives the closed approximations)."""
    x, w = np.polynomial.legendre.leggauss(n)
    x, w = (x + 1) * l / 2, w * l / 2
    K = .5 / (1 + (x[:, None] - x)**2)**1.5                                  # wall to opposite wall, per length
    back = lambda d: .5 * (1 - d / np.sqrt(1 + d**2))                        # from a wall point at distance d to the opening
    # flux onto the walls when the opening at x = 0 sends in 1 per length: from the opening, and from the other wall (both walls alike)
    a = np.linalg.solve(np.eye(n) - K * w, back(x))
    return np.sqrt(1 + l * l) - l + 2 * (w * a) @ back(l - x)


def run(l, delta, model, m=8, L=30.0, D=48, S=None, omega=.5, factor=1.0, void=VOID, g=None, start=None):
    g = g or grid(l, m, L, D)
    n1 = density(delta * factor if delta else .1)
    s = dvm.solve(None, None, {"gate1": {"n": n1, "T": T1}, "gate2": {"n": void * n1, "T": T1}}, rate=law(omega) if delta else 0, zeta_pump=1.0, D=D, S=S, mesh=g.mesh, start=start,
                  prandtl=MODELS[model]["prandtl"], es=MODELS[model].get("es", False), tol=1e-6, accelerate=delta > 0)
    P = g.mesh.panels
    back = P["length"][P["label"] == "gate2"].sum() * void
    total = P["length"][P["label"] == "gate1"].sum() + back                  # inflow in units of n1 v1 / (2 sqrt(pi))
    # the solver's inflow carries the small error of its directions: use its own unit, so that no flow means exactly nothing
    return dict(grid=g, s=s, W=(s["fractions"]["gate2"] * total - back) / (1 - void), T0=T1, n1=n1)


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x not in ("eirene", "chain")]
    l, delta, model = float(a[0]), float(a[1]), a[2]
    m, L, D = int((a[3:] or [8])[0]), float((a[4:] or [30])[0]), int((a[5:] or [48])[0])
    S = int(a[6]) if len(a) > 6 and a[6] != "-" else None
    factor = float(a[7]) if len(a) > 7 else 1.0
    omega = 1.0 if "eirene" in sys.argv else .5
    t = time.time()
    res = dict(l=l, delta=delta, model=model, m=m, L=L, D=D, S=S, omega=omega, factor=factor, void="chain" if "chain" in sys.argv else VOID)
    try:
        if "chain" in sys.argv:                                  # no solution from scratch: step down in the density of the vacuum side, the last two give W for none at all (W is linear in it)
            r, W = None, []
            for v in (.1, .03, .01):
                r = run(l, delta, model, m, L, D, S or 8, omega, factor, void=v, g=r and r["grid"], start=r and r["s"])
                W.append(r["W"])
                if abs(r["s"]["balance"] - 1) > 1e-4:
                    raise RuntimeError(f"not converged at vacuum density {v}: balance {r['s']['balance']:.4f}")
            res.update(void="0.03, 0.01 -> 0", W_void=[round(float(w), 5) for w in W])
            r["W"] = 1.5 * W[2] - .5 * W[1]
        else:
            r = run(l, delta, model, m, L, D, S, omega, factor)
        s = r["s"]
        res.update(W=round(float(r["W"]), 5), balance=round(float(s["balance"]), 6), cells=s["mesh"].K, sweeps=s["sweeps"], S=len(s["gates"]["gate1"]["speed"]), T_min=round(float(s["T"].min()), 1))
    except Exception as e:
        res.update(W=None, failed=str(e)[:150])
    table = json.loads((HERE / "sazhin.json").read_text())["slit" if l == 0 else f"l/h {l:g}"]
    if delta:
        near = min(table, key=lambda q: abs(np.log(q[0] / delta)))
        res["published"] = float(np.interp(np.log(delta), np.log([q[0] for q in table]), [q[1] for q in table]))
    else:
        res["published"] = float(exact(l)) if l else 1.0
    print(json.dumps({**res, "seconds": round(time.time() - t, 1)}), flush=True)
