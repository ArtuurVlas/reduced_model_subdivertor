"""Published benchmark with openings: channel of finite length between two large reservoirs, small pressure difference.
Sharipov & Seleznev, J. Phys. Chem. Ref. Data 27 (1998) 657 (read), Table 34, BGK, diffuse walls. G = (L/a) (v0 / (a p)) flow / (dp/p); delta = a * rate * n / v0, a = height.
The reservoirs are square boxes whose three far sides are gates with resting gas. Arguments: L/a, reservoir size / a, cells over the height, D, delta values."""
import sys, time
from pathlib import Path
import numpy as np
W = str(Path(__file__).resolve().parents[3]); sys.path.insert(0, W)
from radiosity.geometry import _assemble, check_geometry
from collisions import dvm
T34 = {(0., 1): .386, (.1, 1): .406, (.2, 1): .421, (.4, 1): .447, (1., 1): .512, (2., 1): .601, (4., 1): .762, (8., 1): 1.0, (10., 1): 1.18, (0., 5): 1.0, (.1, 5): 1.01, (1., 5): 1.10, (4., 5): 1.43, (10., 5): 2.18}
L, R, m, D = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); a = .05; v0 = np.sqrt(2 * dvm.K_B * 300 / dvm.M_D2); b = (R - 1) / 2
p = [("gateA1", 0, 0), ("wall1", R, 0), ("wall2", R, b), ("wall3", R + L, b), ("gateB1", R + L, 0), ("gateB2", 2 * R + L, 0), ("gateB3", 2 * R + L, R), ("wall4", R + L, R), ("wall5", R + L, b + 1), ("wall6", R, b + 1), ("gateA2", R, R), ("gateA3", 0, R)]
geo = _assemble("short channel", None, [{"name": n, "role": "gate" if n[:4] == "gate" else "wall", "points": a * np.array([[x, y]], float)} for n, x, y in p], None); check_geometry(geo, "short channel"); mesh = s = None; e = .005
for d in map(float, sys.argv[5:]):
    n = (d or 1.) * v0 / (a * dvm.RATE_EIRENE); g = {k: {"n": n * (1 + e if k[4] == "A" else 1 - e), "T": 300.} for k, _, _ in p if k[:4] == "gate"}; t = time.time()
    s = dvm.solve(geo, a / m, g, D=D, S=12, mesh=mesh, rate=dvm.RATE_EIRENE if d else 0, accelerate=d > 0, tol=1e-7); mesh = s["mesh"]; x = mesh.xy[mesh.tri].mean(1) / a; k = (x[:, 0] > R + .2 * L) & (x[:, 0] < R + .8 * L); w = mesh.area[k]
    flow = np.average((s["n"] * s["u"][:, 0])[k], weights=w) * a; G = L * v0 / (a * .5 * n * v0**2) * flow / (2 * e)
    print("L/a %g reservoir %g a, %d cells, delta %-4g: G %.4f, published %.3f (%+.1f %%), sweeps %d, %.0f s" % (L, R, mesh.K, d, G, T34[d, int(L)], 100 * (G / T34[d, int(L)] - 1), s["sweeps"], time.time() - t), flush=True)
