"""The plates of plates.py (temperature ratio 4 and 10, Kn 0.1 ... 2.5) with temperature groups: hot gas against cold gas.
In collisions/groups.py whatever a wall sends back is cold gas, so a hot plate can not be a wall. Here it is an open gate that takes everything and sends in gas of its own temperature: in the steady state
that is the same as a diffuse plate, when nothing flows through. The other plate sends everything back, so nothing does; only the density of the inflow has to be found from the mean density.
Hot groups always collide with the cross section of real D2. The cold plate is at 100 K: from there the viscosity of D2 follows the T^0.722 of the reference best (as in shock.py; rate -6 % at 1000 K).
Models: groups, groups1.4 (groups a factor 2^0.5 apart instead of 2), and for a check of the trick ES-BGK, which must give what plates.py gives.
Arguments: case model [cells over the gap] [D] [S] [L]. Run from the root: python3 docs/research/reference_checks/published2/plates_groups.py 10_05 groups 32 48"""
import json
import sys
import time

import numpy as np

import plates
from common import K_B, M_D2, MODELS, RATE, T1, V1, Grid, dvm, groups, line, steady
from collisions.gas import rate_d2

TC = 100.0


def moments(s):
    """n, n T, energy flux and momentum flux across the gap per triangle, over all groups. SI."""
    if "state" not in s:
        c = s.get("cold", s)
        return c["n"], c["n"] * (c["T"] + M_D2 / (3 * K_B) * c["u"][:, 1]**2), c["q"][:, 1] + 0 * c["n"], c["stress"][:, 2] * M_D2
    n, u, T, dev, flux = s["state"]
    v = K_B * T / M_D2
    heat = flux[..., 1] + u[..., 1] * ((u**2).sum(2) + 5 * v) + 2 * (dev[..., 1] * u[..., 0] + dev[..., 2] * u[..., 1])         # mean of v v^2: heat flux of the group itself, and what its flow carries
    return n.sum(0), (n * (T + M_D2 / (3 * K_B) * (u**2).sum(2))).sum(0), M_D2 / 2 * (n * heat).sum(0), M_D2 * (n * (dev[..., 2] + v + u[..., 1]**2)).sum(0)


def run(case, model, m=32, D=48, S=None, L=32.0):
    ratio, kn = case.split("_")
    ratio, delta = float(ratio), plates.VHS / (float(kn) / 10)
    hot, R0, v = TC * ratio, float(rate_d2(TC)), np.sqrt(2 * K_B * TC / M_D2)
    rate = lambda T: R0 * (np.asarray(T) / TC)**(1 - plates.OMEGA)
    target = delta * v / R0
    half = np.concatenate([[0, .05], np.geomspace(.15, L / 2, 9)])
    xs, ys = np.concatenate([-half[:0:-1], half]), line(0, 1, m, .4, .4)
    g = Grid(xs, ys, lambda x, y: True, lambda x, y, nx, ny: (("gate1" if nx < 0 else "gate2"),) * 2 if nx else (("wall", "cold") if ny < 0 else ("gatehot",) * 2), D)
    n, s = target / ratio**.5, None
    absorb = {k: 1.0 for k in ("gate1", "gate2", "gatehot")}

    def solve(part, start):
        gas = {"gatehot": {"n": n * part, "T": hot}} | {k: {"n": target / ratio**.5 * part, "T": TC * ratio**.5} for k in ("gate1", "gate2")}
        if model.startswith("groups"):
            return groups.solve(None, None, gas, rate=rate, ratio=float(model[6:] or 2) if model[6:] != "1.4" else 2**.5, zeta_pump=1.0, absorbance=absorb, D=D, S=S, mesh=g.mesh, start=start, tol=1e-4, T_wall=TC)
        return dvm.solve(None, None, gas, rate=rate, absorbance=absorb, D=D, S=S, mesh=g.mesh, start=start, tol=1e-6 if part == 1 else 1e-3, T_wall=TC, T_max=2 * hot, prandtl=MODELS[model]["prandtl"], es=MODELS[model].get("es", False))
    for it in range(12):
        s = steady(solve, s, (1,) if delta < 1 else (.1, .3, 1))
        a, k = g.mesh.area, g.first[:, len(xs) // 2 - 1:len(xs) // 2 + 1]
        N, E, q, P = (((f[k] * a[k] + f[k + 1] * a[k + 1]).sum(1) / (a[k] + a[k + 1]).sum(1)) for f in moments(s))
        mean = (N * np.diff(ys)).sum() / target
        if abs(mean - 1) < 1e-4:
            break
        n /= mean
    unit = target * K_B * TC
    return dict(grid=g, s=s, target=target, mean=mean, rounds=it + 1, y=(ys[1:] + ys[:-1]) / 2, dy=np.diff(ys), n=N, T=E / N * T1 / TC, q=q / (unit * v) * target * K_B * T1 * V1, P=(P - K_B * E) / unit * target * K_B * T1)           # in the units plates.compare expects


if __name__ == "__main__":
    case, model = sys.argv[1:3]
    m, D = (int(v) for v in (sys.argv[3:5] or (32, 48)))
    S = int(sys.argv[5]) if len(sys.argv) > 5 and sys.argv[5] != "-" else None
    L = float(sys.argv[6]) if len(sys.argv) > 6 else 32.0
    t = time.time()
    r = run(case, model, m, D, S, L)
    at = lambda z: [round(float(v), 6) for v in np.interp([.1, .5, .9], r["y"], z)]
    q = r["q"] / (r["target"] * K_B * T1 * V1)
    print(json.dumps(dict(case=case, model=model if model.startswith("groups") else model + " hot gate", m=m, D=D, S=S, L=L, cells=r["grid"].mesh.K, rounds=r["rounds"], mean=round(float(r["mean"]), 6), seconds=round(time.time() - t, 1), T=at(r["T"] / T1), n=at(r["n"] / r["target"]),
                          q=round(float(np.average(q, weights=r["dy"])), 6), q_spread=round(float(np.ptp(q) / abs(q.mean())), 5), rms_and_max_percent=plates.compare(r, case))), flush=True)
