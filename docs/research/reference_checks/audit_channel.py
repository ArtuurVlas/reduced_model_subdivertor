"""Published benchmark for collisions/dvm.py and collisions/fluid.py: flow through a long plane channel between parallel plates, from thin to dense gas.
Sharipov & Seleznev, J. Phys. Chem. Ref. Data 27 (1998) 657 (read): Table 1 and 3 (Poiseuille, BGK), Table 11 (thermal creep: BGK and S model), Table 18 (heat flux).
delta = height * collision rate / v0 = sqrt(pi)/2 * height / mean free path. Flow G = flow / (height * pressure / v0) = -G_P (h/p) dp/dx + G_T (h/T) dT/dx, heat flux the same with Q.
S model = Shakhov, prandtl 2/3. The solver is used as it is: gates at both ends, the values are taken from the middle 30 % of the channel.
Arguments: poiseuille | creep, prandtl, cells over the height, length / height, D, S, delta values."""
import sys, time
from pathlib import Path
import numpy as np
W = str(Path(__file__).resolve().parents[3]); sys.path.insert(0, W)
from radiosity.geometry import _assemble, check_geometry
from collisions import dvm, fluid
GP = {50: 50 / 6 + 1.016, 100: 100 / 6 + 1.016, .1: 2.0314, .5: 1.6017, 1: 1.5389, 2: 1.5942, 5: 1.9883, 10: 2.7638}            # BGK, Cercignani & Pagani; 50 and 100: hydrodynamic limit with slip, delta / 6 + 1.016
GT = {1.: {.1: .6948, 1: .2950, 10: .0663}, 2 / 3: {.1: .7328, 1: .3656, 10: .09834}}; QT = {1.: {.1: 3.8460, 1: 1.4182, 10: .2334}, 2 / 3: {.1: 4.0553, 1: 1.7543, 10: .3407}}
case, pr, m, L, D, S = sys.argv[1], float(eval(sys.argv[2])), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]); H = .05; N = 40 if case == "creep" else 1; dT = 6.
names = ["bottom%d" % i for i in range(N)] + ["gate2"] + ["top%d" % i for i in range(N)] + ["gate1"]; X = np.linspace(0, L * H, N + 1)
pts = [(x, 0.) for x in X[:-1]] + [(L * H, 0.)] + [(x, H) for x in X[:0:-1]] + [(0., H)]
geo = _assemble("channel", None, [{"name": n, "role": "gate" if n[:4] == "gate" else "wall", "points": np.array([p])} for n, p in zip(names, pts)], None); check_geometry(geo, "channel")
Tx = lambda x: 300 + dT * (x / (L * H) - .5) if case == "creep" else 300. + 0 * x
Tw = {n: float(Tx((i + .5) * L * H / N)) for i in range(N) for n in ("bottom%d" % i, "top%d" % (N - 1 - i))}; mesh = None; v0 = np.sqrt(2 * dvm.K_B * 300 / dvm.M_D2)


def slopes(n, u, T, q, xy, tri, area):
    x = xy[tri].mean(1)[:, 0]; k = abs(x / (L * H) - .5) < .15; w = area[k]; p = n * dvm.K_B * T; P, Tm = np.average(p[k], weights=w), np.average(T[k], weights=w)
    # flow through every section, averaged over the window; gradients: straight line through the cells
    fit = lambda f: np.polyfit(x[k], f[k], 1, w=np.sqrt(w))[0]; vm = np.sqrt(2 * dvm.K_B * Tm / dvm.M_D2)
    return 2 * np.average(n[k] * u[k, 0], weights=w) * dvm.M_D2 * vm / (2 * P), H / P * fit(p), H / Tm * fit(T), 2 * np.average(q[k, 0], weights=w) / (P * vm), H * dvm.RATE_EIRENE * np.average(n[k], weights=w) / vm


for d in map(float, sys.argv[7:]):
    n = d * v0 / (H * dvm.RATE_EIRENE); e = .01 if case != "creep" else 0
    ends = {"gate1": {"n": n * (1 + e) * 300 / Tx(0.), "T": float(Tx(0.))}, "gate2": {"n": n * (1 - e) * 300 / Tx(L * H), "T": float(Tx(L * H))}}
    t = time.time(); s = dvm.solve(geo, H / m, ends, D=D, S=S, mesh=mesh, accelerate=True, T_wall=Tw, tol=1e-7, prandtl=pr); mesh = s["mesh"]
    G, xp, xt, Q, dl = slopes(s["n"], s["u"], s["T"], s["q"], mesh.xy, mesh.tri, mesh.area)
    if case == "poiseuille":
        try:
            f = fluid.solve(geo, H / m, ends); x = np.asarray(f["nodes"])[f["tri"]].mean(1)[:, 0]; g = slopes(f["n"], f["u"], 0 * f["n"] + 300., 0 * f["u"], f["nodes"], f["tri"], f["area"]); fl = "%.4f (%+.1f %%)" % (-g[0] / g[1], 100 * (-g[0] / g[1] / GP[d] - 1))
        except RuntimeError as err: fl = str(err)
        print("Poiseuille delta %-4g (%.4f): G_P %.4f, published %.4f (%+.2f %%) | fluid with slip %s | cells/mfp size %.2f, sweeps %d, %.0f s" % (d, dl, -G / xp, GP[d], 100 * (-G / xp / GP[d] - 1), fl, d / m * 2 / np.pi**.5, s["sweeps"], time.time() - t), flush=True)
    else:
        a = (G + GP.get(d, 0) * xp) / xt; qt = (-Q) / xt      # the small pressure gradient that is left is taken out with the published G_P
        print("Thermal creep Pr %.2f delta %-4g: G_T %.4f, published %.4f (%+.1f %%) | Q_T %.4f, published %.4f (%+.1f %%) | left-over pressure term %.4f | sweeps %d, %.0f s"
              % (pr, d, a, GT[pr].get(d, np.nan), 100 * (a / GT[pr][d] - 1), qt, QT[pr][d], 100 * (qt / QT[pr][d] - 1), -GP[d] * xp / xt, s["sweeps"], time.time() - t), flush=True)
