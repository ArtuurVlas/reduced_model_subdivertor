"""Square cavity with a hot bottom (600 K) and three cold walls (300 K), Maxwell molecules (viscosity ~ T: the law EIRENE's constant rate stands for). Normal heat flux along the bottom and up the middle.
Reference (heated_cavity.npz, read_heated_cavity.py; references2.toml [rana]): DSMC of Rana, Mohammadzadeh & Struchtrup, Continuum Mech. Thermodyn. 27 (2015) 433: 200 x 200 cells, against 300 x 300 less than 0.2 % on the total heat; Kn = 0.05, 0.13, 0.3.
Kn = viscosity / (rho0 sqrt(R T0) L) at T0 = 273 K, so delta = 1 / (sqrt(2) Kn); q in rho0 sqrt(R T0)^3.
Closed box as in thermal_cavity.py. The corners between hot and cold wall have a jump; the averages leave out the outermost 2 % on each side, the full ones are given too.
eirene: BGK with the rate raised by EIRENE's factor at the real temperature (common.law_eirene; before 2026-12-27 1.37 everywhere).
Arguments: case (005 013 030) model [m] [D] [S] [eirene]. Run from the root: python3 docs/research/reference_checks/published2/heated_cavity.py 013 Shakhov 40 48"""
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "published"))
from common import K_B, MODELS, T1, V1, Grid, density, dvm, law, law_eirene, line, steady  # noqa: E402

COLD, HOT = T1 * 300 / 273, T1 * 600 / 273


def run(case, model, m=40, D=48, S=None, eirene=False, tol=1e-6):
    delta = 1 / (np.sqrt(2) * float(case) / 100)
    x = line(0, 1, m, .2, .2)
    xg = (x[-1] + x[-2]) / 2
    g = Grid(x, x, lambda x, y: True, lambda x, y, nx, ny: ("gate", "cold") if ny > 0 and x == xg else ("wall", "hot" if ny < 0 else "cold"), D)
    target = density(delta)
    n, s = target * 1.2, None
    for it in range(8):
        s = steady(lambda part, start: dvm.solve(None, None, {"gate": {"n": n * part, "T": COLD}}, rate=law_eirene(1.0, 273.0) if eirene else law(1.0), absorbance={"gate": 1.0}, D=D, S=S, mesh=g.mesh, start=start, tol=tol if part == 1 else 1e-3, T_wall={"cold": COLD, "hot": HOT},
                                                 T_max=HOT, prandtl=MODELS[model]["prandtl"], es=MODELS[model].get("es", False)), s)          # without the solver's accelerator: with it Newton's method fails in this closed box from delta 3 on
        mean = np.average(s["n"], weights=g.mesh.area) / target
        if abs(mean - 1) < 2e-5:
            break
        n /= mean
    return dict(grid=g, s=s, target=target, mean=mean, rounds=it + 1)


def compare(r, case):
    g, s = r["grid"], r["s"]
    a, k = g.mesh.area, g.first
    q = (s["q"][k, 1] * a[k] + s["q"][k + 1, 1] * a[k + 1]) / (a[k] + a[k + 1]) / (r["target"] * K_B * T1 * V1) * np.sqrt(2)
    c = (g.xs[1:] + g.xs[:-1]) / 2
    bottom = q[0] + (0 - c[0]) * (q[1] - q[0]) / (c[1] - c[0])
    i = len(c) // 2                                                                  # even number of cells: the two middle columns
    centre = (q[:, i - 1] + q[:, i]) / 2
    centre, y = np.concatenate([[bottom[i - 1:i + 1].mean()], centre]), np.concatenate([[0], c])
    ref, out = np.load(HERE / "heated_cavity.npz"), {}
    for name, x, mine in (("bottom", c, bottom), ("centre", y, centre)):
        d, v = ref[f"{name}_{case}"].T
        b = np.interp(d, x, mine) - v
        inner = (d > .02) & (d < .98)
        out[name] = dict(rms=round(100 * float(np.sqrt((b[inner]**2).mean()) / v.max()), 2), max=round(100 * float(np.abs(b[inner]).max() / v.max()), 2), mean=round(100 * float(b[inner].mean() / v[inner].mean()), 2), rms_all=round(100 * float(np.sqrt((b**2).mean()) / v.max()), 2))
    return float((bottom * np.diff(g.xs)).sum()), [float(np.interp(.5, y, centre)), float(centre[0])], out


if __name__ == "__main__":
    case, model = sys.argv[1:3]
    m, D = (int(v) for v in (sys.argv[3:5] or (40, 48)))
    S = int(sys.argv[5]) if len(sys.argv) > 5 and sys.argv[5] != "-" else None
    e = "eirene" in sys.argv[6:]
    t = time.time()
    r = run(case, model, m, D, S, e)
    Q, at, d = compare(r, case)
    print(json.dumps(dict(case=case, model=model + (" eirene" if e else ""), m=m, D=D, S=len(r["s"]["gates"]["gate"]["speed"]), cells=r["grid"].mesh.K, rounds=r["rounds"], mean=round(float(r["mean"]), 6), sweeps=r["s"]["sweeps"], seconds=round(time.time() - t, 1), heat=round(Q, 6), centre_and_foot=[round(v, 6) for v in at], percent=d)), flush=True)
