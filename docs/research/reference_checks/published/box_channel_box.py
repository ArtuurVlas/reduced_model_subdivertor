"""Two boxes joined by a channel, 600 K gas on one side and 300 K on the other, same pressure, Kn 0.2: centre-line density, temperature and speed against the Boltzmann equation and DSMC
(Jaiswal et al. 2019, arXiv 1905.01385; references.toml [box_channel_box]). Lengths in micrometres, called metres. model "groups": ES-BGK with temperature groups.
Arguments: model [m] [D] [S] [eirene] [factor]; m = cells over the height of the channel. Run from the root: python3 docs/research/reference_checks/published/box_channel_box.py ES-BGK 8 48"""
import json
import sys
import time

import numpy as np

from common import HERE, MODELS, RATE, T1, V1, Grid, density, dvm, groups, join, law, line, reference_temperature
from collisions.gas import rate_d2

MASS, D27420 = 46.5e-27, 27420.0
V_N2 = np.sqrt(2 * 1.380649e-23 * T1 / MASS)
DELTA = 1e-6 * D27420 / (1.656e-5 * (T1 / 273)**.74 * V_N2)            # height p / (viscosity(300 K) v(300 K)) = 3.66


def grid(m, D):
    box, chan = line(0, 2, round(1.6 * m), 1, .25), line(2, 7, round(3 * m), .4, .4)
    side = line(.5, 2, round(1.2 * m), .25, 1)
    xs, ys = join(box, chan, 9 - box[::-1]), join(-side[::-1], line(-.5, .5, m, .5, .5), side)

    def name(x, y, nx, ny):
        if x == xs[0] or (x < 2 and ny):
            return "gate1", "gate1"
        if x == xs[-1] or (x > 7 and ny):
            return "gate2", "gate2"
        return ("wall", f"channel {x:.9f}") if ny else ("wall", "hot" if x < 4 else "cold")
    return Grid(xs, ys, lambda x, y: x < 2 or x > 7 or abs(y) < .5, name, D)


def run(model, m=8, D=48, S=None, omega=.74, factor=1.0, g=None):
    g = g or grid(m, D)
    scale = RATE / rate_d2(T1) if model == "groups" else 1.0       # hot groups always collide with the cross section of real D2: take the density at which real D2 has this rarefaction
    n2 = density(DELTA * factor) * scale
    P = g.mesh.panels
    T_wall = {s: 600.0 if s == "hot" else 300.0 if s == "cold" else 600 - 300 * (float(s.split()[1]) - 2) / 5 for s in np.unique(P["segment"][P["label"] == "wall"])}
    gates = {"gate1": {"n": n2 / 2, "T": 600.0}, "gate2": {"n": n2, "T": 300.0}}
    if model == "groups":
        s = groups.solve(None, None, gates, rate=lambda T: law(omega)(T) / scale, zeta_pump=1.0, D=D, S=S, mesh=g.mesh, T_wall=T_wall, tol=1e-5)
    else:
        s = dvm.solve(None, None, gates, rate=law(omega) if model != "none" else 0, zeta_pump=1.0, D=D, S=S, mesh=g.mesh, T_wall=T_wall, tol=1e-6, accelerate=model != "none",
                      prandtl=MODELS.get(model, MODELS["BGK"])["prandtl"], es=model == "ES-BGK")
    return dict(grid=g, s=s, n1=n2, T0=reference_temperature(P, np.array([T_wall.get(k, np.nan) for k in P["segment"]])))


def centre(r, x):
    """n / n(300 K side), T [K], speed [m/s of N2] at the points x of the centre line."""
    x = np.clip(x, 1e-6, 9 - 1e-6)
    if "groups" in r["s"] and len(r["s"]["groups"]) > 1:                   # only averages per triangle: mean of the four cells around
        s, g = r["s"], r["grid"]
        c = g.mesh.xy[g.mesh.tri].mean(1)
        h = np.diff(g.ys).min()
        k = np.abs(c[:, 1]) < 1.01 * np.abs(c[:, 1]).min() * 3
        n, u, T = (np.interp(x, *_mean(c[k, 0], q[k])) for q in (s["n"], s["u"][:, 0], s["T"]))
        return n / r["n1"], T, np.abs(u) / V1 * V_N2
    n, u, v, T = r["grid"].averages(r["s"], x, 0 * x, 1e-3 + 0 * x, 1e-3 + 0 * x, r["T0"], m=2)
    return n / r["n1"], T, np.hypot(u, v) / V1 * V_N2


def _mean(x, q):
    """Means over the groups of cells with (nearly) the same x."""
    e = np.argsort(x)
    x, q = x[e], q[e]
    k = 4
    n = len(x) // k * k
    return x[:n].reshape(-1, k).mean(1), q[:n].reshape(-1, k).mean(1)


def compare(r):
    d, out = json.loads((HERE / "box_channel_box.json").read_text()), {}
    for who in ("Boltzmann", "DSMC"):
        for i, (q, unit, scale) in enumerate((("n", 6.62e24, None), ("T", 1.0, None), ("speed", 1.0, 10.7))):
            x, v = np.array(d[f"{q}, {who}"]).T
            got = centre(r, x)[i]
            e = 100 * (got - v / unit) / (scale or v / unit)
            out[f"{q} {who}"] = [round(float(np.sqrt((e**2).mean())), 3), round(float(np.abs(e).max()), 3), round(float(e.mean()), 3)]
    return out


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "eirene"]
    model, m, D = a[0], int((a[1:] or [8])[0]), int((a[2:] or [48])[0])
    S = int(a[3]) if len(a) > 3 and a[3] != "-" else None
    factor, omega = float(a[4]) if len(a) > 4 else 1.0, 1.0 if "eirene" in sys.argv else .74
    t = time.time()
    res = dict(model=model, m=m, D=D, S=S, omega=omega, factor=factor)
    try:
        r = run(model, m, D, S, omega, factor)
        s = r["s"]
        x = np.linspace(0, 9, 19)
        n, T, u = centre(r, x)
        c, w = r["grid"].mesh.xy[r["grid"].mesh.tri].mean(1), r["grid"].mesh.area
        k = (c[:, 0] > 2) & (c[:, 0] < 7)
        res.update(net_flow=round(float((s["n"] * s["u"][:, 0] * w)[k].sum() / 5 / (r["n1"] * V1)), 7))      # through the channel, in n(300 K) v(300 K) height
        res.update(cells=s["mesh"].K, balance=round(float(s["balance"]), 6), speed_peak=round(float(centre(r, np.linspace(0, 9, 181))[2].max()), 4), flow=float(s["fractions"]["gate2"]), T_mid=round(float(T[9]), 3), n_mid=round(float(n[9]), 5), rms_max_mean_percent=compare(r))
    except Exception as e:
        res.update(failed=str(e)[:150])
    print(json.dumps({**res, "seconds": round(time.time() - t, 1)}), flush=True)
