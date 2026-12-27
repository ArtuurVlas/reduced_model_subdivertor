"""Temperature groups in the two closed boxes with a hot wall: the cavity with a hot bottom (heated_cavity.py) and the solid hot bar in a cold box (beam.py). Same meshes, same published values.
For the groups everything that a wall sends back is cold gas, so the hot surface is made of open gates, one per panel, whose inflow is iterated until nothing passes (common.diffuse).
With ES-BGK or Shakhov (one gas) this must give what heated_cavity.py and beam.py give: the check of the method.
Arguments: cavity|bar case model [m] [D]. Run from the root: python3 docs/research/reference_checks/published2/hot_walls_groups.py cavity 013 "groups Shakhov" 20 48"""
import json
import sys
import time

import numpy as np

import beam
import heated_cavity
from common import GROUPS, MODELS, Grid, density, diffuse, dvm, join, law, line, negative, solve_groups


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
    return dict(grid=g, **diffuse(solve, gates, own.HOT, g.mesh, target))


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
    print(json.dumps(out), flush=True)
