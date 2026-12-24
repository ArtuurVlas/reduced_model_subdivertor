"""How many rounds does the exchange at the gates need? Stand-in for the plasma side: a fixed inflow, plus a share of what came back, which returns
through the same gate at 1000 K. Each round costs one EIRENE run. Plain repetition, and with the last answers extrapolated (Anderson, depth 2).
Arguments: gate Kn of the fixed inflow, share."""
import sys
from pathlib import Path
import numpy as np
W = str(Path(__file__).resolve().parents[3]); sys.path.insert(0, W)
from collisions import dvm
from radiosity.geometry import load_geometry
geo = load_geometry(W + "/geometries/jt60sa_subdivertor.toml"); G = ("gate1", "gate2"); L = {"gate1": .158449, "gate2": .103586}
Kn, share = float(sys.argv[1]), float(sys.argv[2]); n = 9e19 / Kn; mesh = last = None
per_n = np.sqrt(dvm.K_B * 1000. / (2 * np.pi * dvm.M_D2))                                 # flux of gas of density 1 at 1000 K

def answer(back):
    """back (2,): flux [1/(m s)] that the plasma side sends in again -> flux that comes out of the gates."""
    global mesh, last
    g = {x: [{"n": n, "T": 1500.}, {"n": max(b, 0) / L[x] / per_n + 1e10, "T": 1000.}] for x, b in zip(G, back)}
    s = dvm.solve(geo, .02, g, absorbance={x: 1. for x in G}, D=16, S=12, mesh=mesh, accelerate=True, tol=1e-6, T_max=1500.); mesh = s["mesh"]; last = s
    return np.array([s["fractions"][x] for x in G]) * s["inflow"]
for method in ("plain", "extrapolated"):
    b, X, R, log = np.zeros(2), [], [], []
    for it in range(14):
        r = share * answer(b) - b; pumped = last["fractions"]["pumped"] * last["inflow"]; log.append(pumped)
        X.append(b); R.append(r)
        k = min(2, len(X) - 1) if method == "extrapolated" else 0
        if k:
            dX, dR = np.stack([X[-i] - X[-i - 1] for i in range(1, k + 1)], 1), np.stack([R[-i] - R[-i - 1] for i in range(1, k + 1)], 1)
            c = np.linalg.lstsq(dR, r, rcond=None)[0]; b = b + r - (dX + dR) @ c
        else:
            b = b + r
        if np.linalg.norm(r) < 1e-5 * last["inflow"]: break
    e = np.abs(np.array(log) / log[-1] - 1); ok = lambda t: next(i + 1 for i in range(len(e)) if (e[i:] < t).all())
    print("Kn %g, share sent back %.1f, %-12s rounds until the pumped flux is within 1 %%: %d, 0.1 %%: %d" % (Kn, share, method, ok(.01), ok(.001)), "error per round [%]", (100 * e[:8]).round(2), flush=True)
