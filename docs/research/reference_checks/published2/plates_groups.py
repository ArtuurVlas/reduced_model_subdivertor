"""The plates of plates.py (temperature ratio 4 and 10, Kn 0.1 ... 2.5) with temperature groups: hot gas against cold gas.
In collisions/groups.py whatever a wall sends back is cold gas, so a hot plate can not be a wall. Here it is an open gate that takes everything and sends in gas of its own temperature: in the steady state
that is the same as a diffuse plate, when nothing flows through. The other plate sends everything back, so nothing does; only the density of the inflow has to be found from the mean density.
Cross section of the published gas (common.molecules). Results of 2026-12-27 before 04:30 had that of real D2, with the cold plate at 100 K (results/plates_groups_d2.jsonl).
Models: groups and groups Shakhov (cold group with ES-BGK or Shakhov), either with 1.4 behind it (groups a factor 2^0.5 apart instead of 2), and for a check of the trick ES-BGK, which must give what plates.py gives.
Arguments: case model [cells over the gap] [D] [S] [L]. Run from the root: python3 docs/research/reference_checks/published2/plates_groups.py 10_05 groups 32 48"""
import json
import sys
import time

import numpy as np

import plates
from common import GROUPS, K_B, M_D2, MODELS, T1, V1, Grid, density, dvm, law, line, negative, solve_groups, steady


def run(case, model, m=32, D=48, S=None, L=32.0):
    ratio, kn = case.split("_")
    ratio, delta = float(ratio), plates.VHS / (float(kn) / 10)
    hot, target = T1 * ratio, density(delta)
    half = np.concatenate([[0, .05], np.geomspace(.15, L / 2, 9)])
    xs, ys = np.concatenate([-half[:0:-1], half]), line(0, 1, m, .4, .4)
    g = Grid(xs, ys, lambda x, y: True, lambda x, y, nx, ny: (("gate1" if nx < 0 else "gate2"),) * 2 if nx else (("wall", "cold") if ny < 0 else ("gatehot",) * 2), D)
    n, s = target / ratio**.5, None
    absorb = {k: 1.0 for k in ("gate1", "gate2", "gatehot")}

    def solve(part, start):
        gas = {"gatehot": {"n": n * part, "T": hot}} | {k: {"n": target / ratio**.5 * part, "T": T1 * ratio**.5} for k in ("gate1", "gate2")}
        if model.split("1.4")[0].strip() in GROUPS:
            return solve_groups(model.split("1.4")[0].strip(), gas, plates.OMEGA, 1e-4, ratio=2**.5 if "1.4" in model else 2.0, zeta_pump=1.0, absorbance=absorb, D=D, S=S, mesh=g.mesh, start=start, T_wall=T1)
        return dvm.solve(None, None, gas, rate=law(plates.OMEGA), absorbance=absorb, D=D, S=S, mesh=g.mesh, start=start, tol=1e-6 if part == 1 else 1e-3, T_wall=T1, T_max=2 * hot, prandtl=MODELS[model]["prandtl"], es=MODELS[model].get("es", False))
    for it in range(12):
        s = steady(solve, s, (1,) if delta < 1 else (.1, .3, 1))
        f = plates.strips(g, s)
        mean = (f["n"] * np.diff(ys)).sum() / target
        if abs(mean - 1) < 1e-4:
            break
        n /= mean
    return dict(grid=g, s=s, target=target, mean=mean, rounds=it + 1, y=(ys[1:] + ys[:-1]) / 2, dy=np.diff(ys), **f)


if __name__ == "__main__":
    case, model = sys.argv[1:3]
    m, D = (int(v) for v in (sys.argv[3:5] or (32, 48)))
    S = int(sys.argv[5]) if len(sys.argv) > 5 and sys.argv[5] != "-" else None
    L = float(sys.argv[6]) if len(sys.argv) > 6 else 32.0
    t = time.time()
    r = run(case, model, m, D, S, L)
    at = lambda z: [round(float(v), 6) for v in np.interp([.1, .5, .9], r["y"], z)]
    q = r["q"] / (r["target"] * K_B * T1 * V1)
    print(json.dumps(dict(case=case, model=model if model.startswith("groups") else model + " hot gate", m=m, D=D, S=S, L=L, cells=r["grid"].mesh.K, rounds=r["rounds"], mean=round(float(r["mean"]), 6), seconds=round(time.time() - t, 1), negative=negative(r["s"]), T=at(r["T"] / T1), n=at(r["n"] / r["target"]),
                          q=round(float(np.average(q, weights=r["dy"])), 6), q_spread=round(float(np.ptp(q) / abs(q.mean())), 5), rms_and_max_percent=plates.compare(r, case))), flush=True)
