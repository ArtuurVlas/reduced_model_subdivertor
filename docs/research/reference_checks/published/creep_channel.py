"""Channel of length 5 h between two reservoirs of different temperature and pressure: whole fields against the hard-sphere Boltzmann solution and DSMC (Boltzmann-SI, see references.toml [creep_channel]).
Arguments: case Kn model [m] [D] [S] [rate]: m = cells across the gap, D = directions over half a turn, rate = hs (default) or eirene (constant), a number = factor on the rarefaction.
Run from the root: python3 docs/research/reference_checks/published/creep_channel.py D5 10 ES-BGK 8 48"""
import json
import sys
import time

import numpy as np

from common import GROUPS, HERE, MODELS, T1, V1, Grid, density, dvm, join, law, line, reference_temperature, solve_groups

CASES = {"D3": (.16, .32), "D4": (1.96, 1.12), "D5": (1.21, .88)}
R, L = 10.0, 5.0


def grid(m, D):
    """m cells across the gap (finer at the walls), cells growing away from the openings of the channel."""
    e = 1 / m
    xr = line(0, R, round(2.2 * m), 1, .18)
    gap = line(-.5, .5, m, .5, .5)
    side = line(.5, R / 2, round(1.25 * m), .15, 1)
    xs = join(xr, R + line(0, L, round(3.0 * m), .3, .3), 2 * R + L - xr[::-1])
    ys = join(-side[::-1], gap, side)
    inside = lambda x, y: not (R < x < R + L and abs(y) > .5)

    def name(x, y, nx, ny):
        if x == xs[0]:
            return "gate1", "gate1"
        if x == xs[-1]:
            return "gate2", "gate2"
        if R < x < R + L:
            return "wall", f"channel {x:.9f}"
        return ("wall", "wall 1") if x <= R else ("wall", "wall 2")
    return Grid(xs, ys, inside, name, D)


def run(case, Kn, model, m=8, D=48, S=None, omega=.5, factor=1.0, tol=1e-6, g=None):
    """factor: on the collision rate (EIRENE's is 1.37 times that of real D2). Hard spheres: delta = 0.8885 / Kn."""
    tr, pr = CASES[case]
    g = g or grid(m, D)
    n1 = density(.8885 / Kn * factor if Kn < np.inf else .1)
    seg = np.unique(g.mesh.panels["segment"][g.mesh.panels["label"] == "wall"])
    T_wall = {s: T1 * {"wall 1": 1.0, "wall 2": tr}.get(s, 1 + (tr - 1) * (float(s.split()[1]) - R) / L if s[0] == "c" else 0) for s in seg}
    gates = {"gate1": {"n": n1, "T": T1}, "gate2": {"n": n1 * pr / tr, "T": T1 * tr}}
    if model in GROUPS:
        s = solve_groups(model, gates, omega, zeta_pump=1.0, D=D, S=S, mesh=g.mesh, T_wall=T_wall)
    else:
        s = dvm.solve(None, None, gates, rate=law(omega) if Kn < np.inf else 0, zeta_pump=1.0,
                      D=D, S=S, mesh=g.mesh, prandtl=MODELS[model]["prandtl"], es=MODELS[model].get("es", False), T_wall=T_wall, tol=tol, accelerate=True)
    P = g.mesh.panels
    T_panel = np.array([T_wall.get(k, np.nan) for k in P["segment"]])
    T0 = reference_temperature(P, T_panel)
    p = g.mesh.xy[g.mesh.tri].mean(1)
    k = (p[:, 0] > R) & (p[:, 0] < R + L)
    flow = (s["n"] * s["u"][:, 0] * g.mesh.area)[k].sum() / L / (n1 * V1)
    return dict(grid=g, s=s, T0=T0, n1=n1, flow=flow)


def compare(r):
    """Differences from the published fields of case D5 at Kn 10, relative to the scale of each: density and temperature to 1, velocity to its mean in the channel."""
    f = np.load(HERE / "creep_channel.npz")
    out = {}
    scale = dict(n=1.0, ux=.0205, uy=.0205, T=1.0)
    for name in ("boltzmann", "dsmc"):
        a = f[name]
        x, y, dx, dy = a[:4]
        got = r["grid"].averages(r["s"], x, y, dx, dy, r["T0"])
        got = [got[0] / r["n1"], got[1] / V1, got[2] / V1, got[3] / T1]
        w = dx * dy
        ch = (x > R) & (x < R + L)
        for part, k in (("channel", ch), ("reservoirs", ~ch)):
            if k.any():
                out[name, part] = {q: (float(np.sqrt(np.average((got[i][k] - a[4 + i][k])**2, weights=w[k])) / scale[q]), float(np.abs(got[i][k] - a[4 + i][k]).max() / scale[q])) for i, q in enumerate(scale)}
    return out


if __name__ == "__main__":
    case, Kn, model = sys.argv[1], float(sys.argv[2]), sys.argv[3]
    m, D = (int(x) for x in (sys.argv[4:6] or (8, 48)))
    S = int(sys.argv[6]) if len(sys.argv) > 6 and sys.argv[6] != "-" else None
    omega = 1.0 if "eirene" in sys.argv[7:] else .5
    factor = next((float(a) for a in sys.argv[7:] if a != "eirene"), 1.0)
    t = time.time()
    r = run(case, Kn, model, m, D, S, omega, factor)
    s = r["s"]
    diff = {" ".join(k): {q: [round(100 * a, 3), round(100 * b, 3)] for q, (a, b) in v.items()} for k, v in compare(r).items()} if case == "D5" and Kn == 10 else {}
    print(json.dumps(dict(case=case, Kn=str(Kn), model=model, m=m, D=D, S=len(s["gates"]["gate1"]["speed"]), omega=omega, factor=factor, flow=round(float(r["flow"]), 7), balance=round(float(s["balance"]), 6),
                          cells=s["mesh"].K, sweeps=s["sweeps"], seconds=round(time.time() - t, 1), rms_and_max_percent=diff)), flush=True)
