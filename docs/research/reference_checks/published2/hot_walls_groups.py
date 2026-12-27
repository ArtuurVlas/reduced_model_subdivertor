"""Temperature groups in the two closed boxes with a hot wall: the cavity with a hot bottom (heated_cavity.py) and the solid hot bar in a cold box (beam.py). Same meshes, same published values.
For the groups everything that a wall sends back is cold gas, so the hot surface is made of open gates, one per panel, whose inflow is iterated until nothing passes (common.diffuse).
Heat and force are counted at the gates ("gates" in the output; at_gates); the values from the cells next to the wall, as in the other two scripts, are given too.
With ES-BGK or Shakhov (one gas) this must give what heated_cavity.py and beam.py give: the check of the method.
Arguments: cavity|bar case model [m] [D]. Run from the root: python3 docs/research/reference_checks/published2/hot_walls_groups.py cavity 013 "groups Shakhov" 20 48"""
import json
import sys
import time
from pathlib import Path

import numpy as np

import beam
import heated_cavity
from common import GROUPS, K_B, M_D2, MODELS, T1, V1, Grid, density, diffuse, dvm, join, law, line, negative, solve_groups


HERE = Path(__file__).resolve().parent


def cavity(case, m, D):
    x = line(0, 1, m, .2, .2)
    g = Grid(x, x, lambda x, y: True, lambda x, y, nx, ny: (f"gate{x:.9f}", "hot") if ny < 0 else ("wall", "cold"), D)
    return g, 1 / (np.sqrt(2) * float(case) / 100), 1.0, heated_cavity


def bar(case, m, D):
    kn, w = (float(v) for v in case.split("_"))
    xs = join(line(0, 1, m, .5, .5), line(1, 5, 5 * m // 2, .4, .4), line(5, 10, 2 * m, .2, 1))
    ys = join(line(0, 1, m, .5, .5), line(1, 3, 3 * m // 2, .4, .4), line(3, 8, 2 * m, .2, 1))
    g = Grid(xs, ys, lambda x, y: not (1 < x < 5 and 1 < y < 3), lambda x, y, nx, ny: (f"gate{x:.9f} {y:.9f}", "hot") if 0 < x < 10 and 0 < y < 8 else ("wall", "cold"), D)
    return g, np.sqrt(np.pi) / 2 / kn, w, beam


def at_gates(s, gates, T, mesh):
    """Heat [W/m] and force (x, y) [N/m] of every hot panel, counted from the molecules that go through its gate: in and out are equally many, those that come in have the energy 2 k T and the pressure of a half Maxwellian.
    Exact, needs no values of the gas near the wall. The groups have a flat source in every cell, so that their heat flux and stress in the cells next to a hot wall, from which heated_cavity.py and beam.py draw a line to
    the wall, are not good there: solid hot bar, Kn 0.2: -32 and -26 % from the cells (m 4 and 8; seen first, 2026-12-27), -3.5 % at the gates. ES-BGK: -4.5 % from the cells, -3.5 % at the gates (m 4), -3.8 % from the cells (m 8)."""
    heat, force = [], []
    for g, i in gates.items():
        r = s["gates"][g]
        N, v = r["flux"].sum(), mesh.panels["p1"][i] - mesh.panels["p0"][i]
        heat.append(2 * K_B * T * N - (r["flux"] * r["energy"]).sum())
        into = np.array([v[1], -v[0]]) / np.hypot(*v)                                                                 # out of the gas, into the wall
        speed = np.broadcast_to(r["speed"], r["flux"].shape)
        hit = M_D2 * np.array([(r["flux"] * speed * f(r["angle"])[None, :, None]).sum() for f in (np.cos, np.sin)])
        force.append(hit + into * M_D2 * N * np.sqrt(np.pi * K_B * T / 2 / M_D2))
    return np.array(heat), np.array(force)


def run(what, case, model, m, D=48):
    g, delta, omega, own = {"cavity": cavity, "bar": bar}[what](case, m, D)
    P, target = g.mesh.panels, density(delta)
    gates = {l: i for i, l in enumerate(P["label"].tolist()) if l != "wall"}
    kw = dict(absorbance={k: 1.0 for k in gates}, D=D, mesh=g.mesh, T_wall={"cold": own.COLD})

    def solve(gas, start):
        if model in GROUPS:
            return solve_groups(model, gas, omega, start=start, **kw)
        for accelerate in (True, False):
            try:
                return dvm.solve(None, None, gas, rate=law(omega), start=start, tol=1e-6, T_max=own.HOT, accelerate=accelerate, prandtl=MODELS[model]["prandtl"], es=MODELS[model].get("es", False), **kw)
            except RuntimeError as e:
                error = e
        raise error
    r = diffuse(solve, gates, own.HOT, g.mesh, target)
    return dict(grid=g, gates=gates, at_gates=at_gates(r["s"], gates, own.HOT, g.mesh), hot=own.HOT, **r)


if __name__ == "__main__":
    what, case, model = sys.argv[1:4]
    m, D = (int(v) for v in (sys.argv[4:6] or (20, 48)))
    t = time.time()
    r = run(what, case, model, m, D)
    out = dict(case=case, model=model + ("" if model in GROUPS else " hot gates"), m=m, D=D, S=None, cells=r["grid"].mesh.K, rounds=r["rounds"], error=float("%.1e" % r["error"]), mean=round(float(r["mean"]), 6), negative=negative(r["s"]), seconds=round(time.time() - t, 1))
    if what == "cavity":
        Q, at, d = heated_cavity.compare(r, case)
        out.update(heat=round(Q, 6), centre_and_foot=[round(v, 6) for v in at], percent=d)
    else:
        out.update(beam.compare(r, case))
    unit = r["target"] * K_B * T1
    heat, force = r["at_gates"][0].sum() / unit / V1, r["at_gates"][1].sum(0) / unit
    out["gates"] = dict(heat=round(float(heat), 6), force=[round(float(v), 6) for v in force])
    if what == "cavity":                                                                 # heat flux along the bottom against the published points, as in heated_cavity.compare
        P, i = r["grid"].mesh.panels, np.array(list(r["gates"].values()))
        x = (P["p0"][i, 0] + P["p1"][i, 0]) / 2
        o = np.argsort(x)
        q = r["at_gates"][0][o] / P["length"][i][o] / unit / V1 * np.sqrt(2)
        d, v = np.load(HERE / "heated_cavity.npz")[f"bottom_{case}"].T
        inner = (d > .02) & (d < .98)
        b = np.interp(d, x[o], q) - v
        out["gates"]["percent"] = {"heat": round(100 * float(b[inner].mean() / v[inner].mean()), 2), "heat_rms": round(100 * float(np.sqrt((b[inner]**2).mean()) / v.max()), 2)}
    if what == "bar" and "reference" in out:
        out["gates"]["percent"] = {k: round(100 * (float(v) / out["reference"][k] - 1), 2) for k, v in (("heat", heat), ("force_x", force[0]), ("force_y", force[1]))}
    print(json.dumps(out), flush=True)
