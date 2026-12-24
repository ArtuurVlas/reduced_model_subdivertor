"""Heat flux against the temperature gradient in dense gas, BGK and Shakhov: q = -(5/2)(k/m)(mu/Pr) grad T, mu = k T / rate."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from radiosity.geometry import box_geometry
from collisions import dvm
n = float(sys.argv[1]); mesh = None
for pr in (1.0, 2 / 3):
    s = dvm.solve(box_geometry(), .03, {"gate1": {"n": n, "T": 330.}, "gate2": {"n": n, "T": 330.}}, zeta_pump=0., D=24, S=12, accelerate=True, prandtl=pr, mesh=mesh, tol=1e-7)
    mesh = s["mesh"]; m = s["x"][:18 * mesh.K].reshape(mesh.K, 3, 6); X = mesh.xy[mesh.tri]
    T = 300 * (1 + m[..., 3] / m[..., 0] - 2 / 3 * ((m[..., 1:3] / m[..., :1])**2).sum(2))
    g = np.linalg.solve(np.stack([X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]], 1), np.stack([T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]], 1)[..., None])[..., 0]
    inside = np.abs(X.mean(1) - .25).max(1) < .15; k = -2.5 * dvm.K_B / dvm.M_D2 * dvm.K_B * s["T"] / dvm.RATE_EIRENE; k = k[inside, None] * g[inside]; q = s["q"][inside]
    print("n %.0e Pr %.3f: heat flux / (BGK conduction x gradient) = %.3f, expected %.3f; scatter %.2f; gmres" % (n, pr, (q * k).sum() / (k * k).sum(), 1 / pr, np.sqrt(((q - k / pr)**2).sum() / (k * k).sum())), s["gmres"], "balance-1 %.0e" % (s["balance"] - 1), flush=True)
