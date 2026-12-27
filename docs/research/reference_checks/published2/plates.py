"""Gas between two plates at very different temperatures, 273.15 K and 4 or 10 times that: density, temperature, normal stress and heat flux over the gap. Argon, viscosity ~ T^0.722 (force ~ r^-10).
References (read_hot.py, hot.npz): Hu & Cai, arXiv 1910.09355: their Burnett spectral solution of the Boltzmann equation with the inverse power law (M0 = 5, 10, 15: how much of the collision term is exact) and their DSMC. Kn 0.1, 0.5, 2.5 with the free path of variable hard spheres
of the same viscosity: delta = L p / (viscosity v0) at 273.15 K and the mean density = (5 - 2 w)(7 - 2 w) / (15 sqrt(pi)) / Kn = 0.7430 / Kn. (The force constant printed in the paper does not give that viscosity; the shock wave at Mach 9, the same in both papers, confirms this one within 1 %.)
The solver is two-dimensional: a channel of length L (in heights) with open ends that send in gas of the middle temperature, values from its middle; cells long in the direction in which nothing changes. L is varied.
Arguments: case (4_01 4_05 4_25 10_05 10_25) model [cells over the gap] [D] [S] [L] [eirene]. Run from the root: python3 docs/research/reference_checks/published2/plates.py 10_05 Shakhov 32 48 - 32"""
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "published"))
from common import K_B, M_D2, MODELS, T1, V1, Grid, density, dvm, join, law, line, reference_temperature, steady  # noqa: E402

OMEGA = .5 + 2 / 9
VHS = (5 - 2 * OMEGA) * (7 - 2 * OMEGA) / (15 * np.sqrt(np.pi))


def run(case, model, m=32, D=48, S=None, L=32.0, omega=OMEGA, factor=1.0, tol=1e-6):
    ratio, kn = case.split("_")
    ratio, delta = float(ratio), VHS / (float(kn) / 10)
    half = np.concatenate([[0, .05], np.geomspace(.15, L / 2, 9)])                 # fine in the middle, where the values are taken
    xs, ys = np.concatenate([-half[:0:-1], half]), line(0, 1, m, .4, .4)
    g = Grid(xs, ys, lambda x, y: True, lambda x, y, nx, ny: (("gate1" if nx < 0 else "gate2"),) * 2 if nx else ("wall", "cold" if ny < 0 else "hot"), D)
    target = density(delta * factor)
    n, s = target / ratio**.5, None
    for it in range(12):
        s = steady(lambda part, start: dvm.solve(None, None, {k: {"n": n * part, "T": T1 * ratio**.5} for k in ("gate1", "gate2")}, rate=law(omega), absorbance={"gate1": 1.0, "gate2": 1.0}, D=D, S=S, mesh=g.mesh, start=start,
                                                 tol=tol if part == 1 else 1e-3, T_wall={"cold": T1, "hot": T1 * ratio}, T_max=2 * T1 * ratio, prandtl=MODELS[model]["prandtl"], es=MODELS[model].get("es", False)), s, (1,) if delta < 1 else (.1, .3, 1))
        f = strips(g, s)
        mean = (f["n"] * np.diff(ys)).sum() / target
        if abs(mean - 1) < 1e-4:
            break
        n /= mean
    return dict(grid=g, s=s, target=target, mean=mean, rounds=it + 1, y=(ys[1:] + ys[:-1]) / 2, dy=np.diff(ys), **{k: v for k, v in f.items()})


def strips(g, s):
    """n, T, q, P (normal stress minus pressure) over the gap, average over the two middle columns. SI."""
    a, k = g.mesh.area, g.first
    i = len(g.xs) // 2
    k = k[:, i - 1:i + 1]
    mean = lambda f: ((f[k] * a[k] + f[k + 1] * a[k + 1]).sum(1) / (a[k] + a[k + 1]).sum(1))
    n, E = mean(s["n"]), mean(s["n"] * s["T"])
    return dict(n=n, T=E / n, q=mean(s["q"][:, 1]), P=mean(s["stress"][:, 2] * M_D2 - s["n"] * K_B * s["T"] - s["n"] * M_D2 * s["u"][:, 1]**2))


def compare(r, case):
    ratio, kn = case.split("_")
    f = np.load(HERE / "hot.npz")
    key = f"plates_Twr{ratio}Kn{kn}"
    rho0, v = 9.282e-6, np.sqrt(2 * K_B * 273.15 / 6.63e-26)
    p0 = rho0 * v**2 / 2
    unit = dict(rho=(r["n"] / r["target"], rho0), T=(r["T"] / T1, 273.15), P=(r["P"] / (r["target"] * K_B * T1), p0), q=(r["q"] / (r["target"] * K_B * T1 * V1), p0 * v))
    out = {}
    for who in ("dsmc", "M15", "M5"):
        for q, (mine, u) in unit.items():
            d = f[f"{key}_{q}_{who}"]
            d = d[(d[:, 0] > -.499) & (d[:, 0] < .499)]
            x, a = d[:, 0] + .5, d[:, 1] / u
            b = np.interp(x, r["y"], mine)
            edge = (x < r["y"][0]) | (x > r["y"][-1])                              # beyond the outermost cell centres: straight on
            k = np.where(x < .5, 0, -2)
            b = np.where(edge, mine[k] + (x - r["y"][k]) * (mine[k + 1] - mine[k]) / (r["y"][k + 1] - r["y"][k]), b)
            scale = np.ptp(a) if q == "T" else np.abs(a).max()
            out.setdefault(who, {})[q] = [round(100 * float(np.sqrt(((b - a)**2).mean()) / scale), 2), round(100 * float(np.abs(b - a).max() / scale), 2)]
            if q == "q":
                out[who]["heat_percent"] = round(100 * float(np.average(mine, weights=r["dy"]) / a.mean() - 1), 2)
    return out


if __name__ == "__main__":
    case, model = sys.argv[1:3]
    m, D = (int(v) for v in (sys.argv[3:5] or (32, 48)))
    S = int(sys.argv[5]) if len(sys.argv) > 5 and sys.argv[5] != "-" else None
    L = float(sys.argv[6]) if len(sys.argv) > 6 else 32.0
    e = "eirene" in sys.argv[7:]
    t = time.time()
    r = run(case, model, m, D, S, L, *((1.0, 1.37) if e else (OMEGA, 1.0)))
    at = lambda z: [round(float(v), 6) for v in np.interp([.1, .5, .9], r["y"], z)]
    print(json.dumps(dict(case=case, model=model + (" eirene" if e else ""), m=m, D=D, S=len(r["s"]["gates"]["gate1"]["speed"]), L=L, cells=r["grid"].mesh.K, rounds=r["rounds"], mean=round(float(r["mean"]), 6), seconds=round(time.time() - t, 1),
                          T=at(r["T"] / T1), n=at(r["n"] / r["target"]), q=round(float(np.average(r["q"], weights=r["dy"]) / (r["target"] * K_B * T1 * V1)), 6), q_spread=round(float(np.ptp(r["q"]) / abs(r["q"].mean())), 5), rms_and_max_percent=compare(r, case))), flush=True)
