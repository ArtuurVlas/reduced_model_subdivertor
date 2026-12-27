"""The continuum end: square cavity with a lid at uniform speed against the incompressible Navier-Stokes solution of Marchi, Suero & Araki 2009 (1024 x 1024 cells, stated error below 1e-4 of the lid speed;
continuum_cavity.json), u on the vertical and v on the horizontal centre line, 15 points each.
A gas is never exactly that: Re = 2 delta U / v0, so at a given Re a slower lid means a denser gas, less slip (Kn = 0.886 / delta) and less compression (Mach^2). Both must go to zero with U: the
difference from the table has to fall with the mesh AND with U. No number is fitted. Table class: "NS" (exact for Kn -> 0, Mach -> 0).
Arguments: Re (10 100 400 1000) U/v0 model [m] [D] [file.npz: also both profiles at 201 points, for a figure]. Run from the root: python3 docs/research/reference_checks/published2/continuum_cavity.py 100 0.1 ES-BGK 24 24"""
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "published"))
import lid_cavity  # noqa: E402
from common import T1, V1  # noqa: E402

TABLE = json.loads((HERE / "continuum_cavity.json").read_text())


def lines(r, p=np.array(TABLE["x"])):
    """u(1/2, y) and v(x, 1/2) at the points p (default: those of the table), in units of the lid speed; mean of both sides of the line."""
    f = lambda x, y, k: r["grid"].fields(r["s"], x, y, T1)[k]
    side = (-1e-6, 1e-6)
    u = np.mean([f(np.full(len(p), .5 + a), p + b, 1) for a in side for b in side], 0)
    v = np.mean([f(p + a, np.full(len(p), .5 + b), 2) for a in side for b in side], 0)
    return u / V1 / r["U"], v / V1 / r["U"]


if __name__ == "__main__":
    Re, U, model = sys.argv[1], float(sys.argv[2]), sys.argv[3]
    m, D = (int(x) for x in (sys.argv[4:6] or (24, 24)))
    t = time.time()
    r = lid_cavity.run((float(Re) / 2 / U, U), model, m, D, None, shape=np.ones_like, goal=1e-5)
    u, v = lines(r)
    if len(sys.argv) > 6:
        fine = np.linspace(1e-4, 1 - 1e-4, 201)
        np.savez(sys.argv[6], x=fine, u=lines(r, fine)[0], v=lines(r, fine)[1])
    d = 100 * np.concatenate([u - TABLE[Re]["u(1/2,y)"], v - TABLE[Re]["v(x,1/2)"]])
    print(json.dumps(dict(Re=float(Re), U=U, Kn=round(np.sqrt(np.pi) / 2 / (float(Re) / 2 / U), 6), model=model, m=m, D=D, cells=r["s"]["mesh"].K, rounds=r["rounds"], error=float("%.1e" % r["error"]), sweeps=r["sweeps"],
                          seconds=round(time.time() - t, 1), percent_of_lid={"rms": round(float(np.sqrt((d**2).mean())), 4), "max": round(float(np.abs(d).max()), 4)}, u=np.round(u, 6).tolist(), v=np.round(v, 6).tolist())), flush=True)
