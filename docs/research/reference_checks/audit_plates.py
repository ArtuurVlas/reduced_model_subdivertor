"""Heat between two parallel plates at a temperature ratio of 7 (0.25 and 1.75 times the mean), no flow: collisions/dvm.py against published values.
Ambrus, Sharipov & Sofonea, arXiv 1909.11552, Fig. 4 (points read from the drawing commands in the PDF, 4He at about 300 K; between 100 and 1000 K they change by less than 0.001):
DSMC with ab initio forces, and their own solution of the Shakhov equation. Q = q T_ref / (p_ref v0 dT), p_ref from the mean density, delta = height p_ref / (viscosity(T_ref) v0), v0 = sqrt(2 k T_ref / m).
A noble gas: no rotation. Viscosity ~ T^0.69 (helium near 300 K). Solver used as it is: open ends far away, values from the middle 20 % of the channel, inflow adjusted until delta is right.
Run from the root: python3 docs/research/reference_checks/audit_plates.py <delta> [prandtl] [length / height] [cells over the height] [D] [S]   (environment ES=1: ES-BGK, published 0.1228 / 0.3144 / 0.3970 at delta 10 / 1 / 0.1)"""
import os, sys, time
import numpy as np
sys.path.insert(0, ".")
from collisions import dvm
from radiosity.constants import K_B, M_D2
from radiosity.geometry import _assemble, check_geometry
PUBLISHED = {10.: (0.12362, 0.12431), 1.: (0.30969, 0.31957), .1: (0.3941, 0.39834)}         # DSMC, Shakhov


def heat(delta, pr=2 / 3, L=8., m=8, D=32, S=16, T=300., H=.05, es=False):
    geo = _assemble("plates", None, [{"name": n, "role": r, "points": np.array([p])} for n, r, p in
                                     (("cold", "wall", (0., 0.)), ("gate2", "gate", (L * H, 0.)), ("hot", "wall", (L * H, H)), ("gate1", "gate", (0., H)))], None); check_geometry(geo, "plates")
    v0 = np.sqrt(2 * K_B * T / M_D2); rate = lambda x: dvm.RATE_EIRENE * (x / T)**.31; n, mesh, s = delta * v0 / (H * dvm.RATE_EIRENE), None, None; aim = n
    for _ in range(4):
        s = dvm.solve(geo, H / m, {g: {"n": n, "T": T} for g in ("gate1", "gate2")}, rate=rate, prandtl=pr, accelerate=True, D=D, S=S, mesh=mesh, T_wall={"cold": .25 * T, "hot": 1.75 * T}, start=s, tol=1e-6, es=es); mesh = s["mesh"]
        x = mesh.xy[mesh.tri].mean(1)[:, 0] / (L * H); k = np.abs(x - .5) < .1; w = mesh.area[k]; mean = np.average(s["n"][k], weights=w)
        if abs(mean / aim - 1) < 2e-3: break
        n *= aim / mean
    return -np.average(s["q"][k, 1], weights=w) * T / (mean * K_B * T * v0 * 1.5 * T), s, mean / aim


if __name__ == "__main__":
    a = sys.argv[1:]; d = float(a[0]); pr = float(eval(a[1])) if len(a) > 1 else 2 / 3; t = time.time()
    Q, s, r = heat(d, pr, *(float(x) for x in a[2:3]), *(int(x) for x in a[3:]), es="ES" in os.environ)
    p = PUBLISHED.get(d, (np.nan,) * 2)
    print("delta %-4g Pr %.2f %-14s: Q %.4f | DSMC %.4f (%+.1f %%) | Shakhov, published %.4f (%+.2f %%) | delta/aim %.4f, %d cells, %.0f s" % (d, pr, " ".join(a[2:]), Q, p[0], 100 * (Q / p[0] - 1), p[1], 100 * (Q / p[1] - 1), r, s["mesh"].K, time.time() - t), flush=True)
