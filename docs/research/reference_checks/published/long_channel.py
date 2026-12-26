"""Long plane channel with a small pressure difference: G_P against the linearised Boltzmann equation (Wu et al. 2017, class C) and the linearised BGK equation (Cercignani & Pagani, class B).
The solver is used as it is: channel of length L heights between two gates; pressure gradient and flow from the middle 30 %.
Wu's hard-sphere table takes the first approximation of the viscosity (its slope at large delta shows that): real delta = table delta / 1.016.
Arguments: delta model [m] [L] [D] [S]. Run from the root: python3 docs/research/reference_checks/published/long_channel.py 1 BGK 8 20 48"""
import json
import sys
import time
import tomllib

import numpy as np

from common import HERE, K_B, M_D2, MODELS, RATE, T1, V1, Grid, density, dvm, line

BGK = {.1: 2.0314, .5: 1.6017, 1: 1.5389, 2: 1.5942, 5: 1.9883, 10: 2.7638}                                    # Sharipov & Seleznev 1998, Table 1


def boltzmann(delta):
    """G_P = 2 M at the real delta: (hard spheres, Maxwell molecules), straight lines in log delta of a smooth quantity between the table points."""
    v = np.array([r for r in tomllib.loads((HERE / "references.toml").read_text())["long_channel"]["values"]])
    out = []
    for col, f in ((1, 1.016), (3, 1.0)):
        d = v[:, 0] / f
        smooth = 2 * v[:, col] - d / 6
        i = np.argsort(np.abs(np.log(d / delta)))[:4]                      # cubic through the four nearest
        out.append(float(np.polyval(np.polyfit(np.log(d[i]), smooth[i], 3), np.log(delta)) + delta / 6))
    return out


def run(delta, model, m=8, L=20.0, D=48, S=None, e=.005):
    xs, ys = line(0, L, round(L * m / 4), .3, .3), line(0, 1, m, .5, .5)
    g = Grid(xs, ys, lambda x, y: True, lambda x, y, nx, ny: ("wall",) * 2 if ny else (("gate1",) * 2 if nx < 0 else ("gate2",) * 2), D)
    n = density(delta)
    s = dvm.solve(None, None, {"gate1": {"n": n * (1 + e), "T": T1}, "gate2": {"n": n * (1 - e), "T": T1}}, rate=RATE, zeta_pump=1.0, D=D, S=S, mesh=g.mesh, tol=1e-8, accelerate=True,
                  prandtl=MODELS[model]["prandtl"], es=MODELS[model].get("es", False))
    x, w = g.mesh.xy[g.mesh.tri].mean(1)[:, 0], g.mesh.area
    k = np.abs(x / L - .5) < .15
    p, w, x = s["n"][k] * K_B * s["T"][k], w[k], x[k]
    slope, P = np.polyfit(x, p, 1, w=np.sqrt(w))[0], np.average(p, weights=w)
    flow = 2 * np.average(s["n"][k] * s["u"][k, 0], weights=w) * M_D2 * V1 / (2 * P)
    return -flow / (slope / P), s


if __name__ == "__main__":
    a = sys.argv[1:]
    delta, model, m, L, D = float(a[0]), a[1], int((a[2:] or [8])[0]), float((a[3:] or [20])[0]), int((a[4:] or [48])[0])
    S = int(a[5]) if len(a) > 5 else None
    t = time.time()
    G, s = run(delta, model, m, L, D, S)
    hs, mx = boltzmann(delta)
    print(json.dumps(dict(delta=delta, model=model, m=m, L=L, D=D, S=len(s["gates"]["gate1"]["speed"]), G=round(float(G), 5), boltzmann_hard_spheres=round(hs, 4), boltzmann_maxwell=round(mx, 4), bgk_published=BGK.get(delta),
                          cells=s["mesh"].K, seconds=round(time.time() - t, 1))), flush=True)
