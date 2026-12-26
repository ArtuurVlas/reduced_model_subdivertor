"""Square cavity with a lid that moves at one speed over its whole width (diffuse walls at one temperature). References:
flow: Ghiroldi & Gibelli, J. Comput. Phys. 258 (2014) 568 (Boltzmann, hard spheres, delta 10 and 50); Frezzotti, Ghiroldi & Gibelli, arXiv 1005.5405 (the same group, other method, delta 0.1, 1, 10);
      Frezzotti et al., arXiv 0903.4044, and the values of Varoutis et al. 2008 quoted there (BGK and similar models: class B);
lines: Su et al., arXiv 1901.01865, and Jaiswal et al., arXiv 1809.10186 (Boltzmann, argon with viscosity ~ T^0.81, 50 m/s, Kn 1 = delta 0.886; cavities.npz).
G = int |u_x| dy over the vertical line through the middle (definition: 1005.5405, eq. before Table 2), here in units of the lid speed. The table of the 2014 paper gives G / Ma = sqrt(5/3) times that:
checked with the profiles in its own figure Vx.pdf, whose integral times sqrt(5/3) = 1.2910 gives the table within 0.4 % at all four speeds (ratio 1.286, 1.292, 1.292, 1.292).
Arguments: case (u50 u10 u1 u01 s1) model [m] [D] [S] [eirene]. Run from the root: python3 docs/research/reference_checks/published2/uniform_lid.py u10 BGK 24 48"""
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "published"))
import lid_cavity  # noqa: E402
from common import K_B, T1, V1  # noqa: E402

V_ARGON = np.sqrt(2 * K_B * 273 / 6.63e-26)
CASES = {"u50": (50.0, .01, .5), "u10": (10.0, .01, .5), "u1": (1.0, .01, .5), "u01": (.1, .01, .5), "s1": (np.sqrt(np.pi) / 2, 50 / V_ARGON, .81)}          # delta, lid speed / v0, exponent of the viscosity
FLOW = {"u50": {"Ghiroldi 2014": (.2340 / np.sqrt(5 / 3), .66)}, "u10": {"Ghiroldi 2014": (.1851 / np.sqrt(5 / 3), .6), "Frezzotti 2011": (.1451, 2.0), "BGK, Frezzotti 2009": (.143, 2.0), "BGK and S, Varoutis": (.145, .4)},
        "u1": {"Frezzotti 2011": (.1039, 2.0), "BGK, Frezzotti 2009": (.103, 2.0), "BGK and S, Varoutis": (.1045, .5)}, "u01": {"Frezzotti 2011": (.0977, 2.0), "BGK, Frezzotti 2009": (.0975, 2.0), "BGK and S, Varoutis": (.09745, .2)}}


def flow(r):
    f = (np.arange(400) + .5) / 400
    u = np.mean([r["grid"].fields(r["s"], np.full(400, .5 + e), f, T1)[1] for e in (-1e-6, 1e-6)], 0) / V1 / r["U"]
    return float(np.abs(u).mean()), float(u.mean() / np.abs(u).mean())


def lines(r):
    """rms and largest difference in % along the published lines: velocity of the lid speed, temperature [K], pressure tensor of the mean pressure."""
    f = np.load(HERE / "cavities.npz")
    at = lambda x, y: [z / s for z, s in zip(r["grid"].fields(r["s"], np.clip(x, 1e-9, 1 - 1e-9), np.clip(y, 1e-9, 1 - 1e-9), T1), (r["n1"], V1 * r["U"], V1 * r["U"], T1))]
    d = {}
    for i, x in enumerate((.102, .610, .814)):
        a = f[f"lid_su_ux_{i}_dg"]
        d.setdefault("Su ux", []).append(at(np.full(len(a), x), a[:, 1])[1] - a[:, 0])
    for i, y in enumerate((.407, .610, .814)):
        a = f[f"lid_su_uy_{i}_dg"]
        d.setdefault("Su uy", []).append(at(a[:, 0], np.full(len(a), y))[2] - a[:, 1])
    for who in ("fine", "coarse", "dsmc"):
        for along in "xy":
            for i, c in enumerate((.2, .4, .6, .8)):
                for name, k, unit in (("Ux", 1, 50.0), ("Uy", 2, 50.0), ("T", 3, 273.0)):
                    key = f"lid_ja_{name}_{along}_{i}_{who}"
                    if key not in f or not len(f[key]):
                        continue
                    a = f[key]
                    p = np.full(len(a), c)
                    d.setdefault(f"Jaiswal {who} {name}", []).append((at(a[:, 0], p) if along == "x" else at(p, a[:, 0]))[k] - a[:, 1] / unit)
    return {k: [round(100 * float(np.sqrt((np.concatenate(v)**2).mean())), 3), round(100 * float(np.abs(np.concatenate(v)).max()), 3)] for k, v in d.items()}


if __name__ == "__main__":
    case, model = sys.argv[1:3]
    m, D = (int(v) for v in (sys.argv[3:5] or (24, 48)))
    S = int(sys.argv[5]) if len(sys.argv) > 5 and sys.argv[5] != "-" else None
    e = "eirene" in sys.argv[6:]
    t = time.time()
    r = lid_cavity.run(CASES[case][:2], model, m, D, S, *((1.0, 1.37) if e else (CASES[case][2], 1.0)), shape=np.ones_like)
    G, net = flow(r)
    out = dict(case=case, model=model + (" eirene" if e else ""), m=m, D=D, S=len(next(iter(r["s"]["gates"].values()))["speed"]), cells=r["s"]["mesh"].K, rounds=r["rounds"], error=float("%.1e" % r["error"]), seconds=round(time.time() - t, 1), G=round(G, 6), net=round(net, 5),
               G_percent={k: round(100 * (G / v - 1), 2) for k, (v, _) in FLOW.get(case, {}).items()})
    if case == "s1":
        out["rms_and_max_percent"] = lines(r)
    print(json.dumps(out), flush=True)
