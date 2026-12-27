"""Square cavity whose lower and upper walls are warmest in the middle (263 K at the corners, 283 K in the middle; side walls 263 K): gas that only moves because of the temperatures. Argon, viscosity ~ T^0.81.
References, both the full Boltzmann equation, two independent groups: Su, Wang, Zhang & Wu (finite differences on 201 x 201 points, "no more than 0.5 %"; Kn 0.1, 0.5, 1) and Jaiswal, Alexeenko & Hu (discontinuous Galerkin, and DSMC; Kn 1).
Both have Kn = sqrt(pi) / 2 / delta: Su in so many words, Jaiswal by "Kn = 2 mu / (n0 m c H), c = sqrt(8 k T0 / (pi m))"; that gives 6.33 Pa for H = 1 mm, the level of the normal stress in their figures (Bird's definition would give 4.88 Pa). So Kn 1 is the same case in both.
Profiles of temperature, velocity, heat flux and shear stress along x, y = 0.1, 0.2, 0.3, 0.4 of one quarter (cavities.npz, read_cavities.py; references2.toml [su], [jaiswal]).
A closed box needs no iteration in the solver: one panel of the wall is an open gate that sends in gas at the temperature of the wall; in a steady state as much goes out there as comes in, which is exactly a diffuse wall. Then the inflow is scaled to the mean density.
Arguments: case (su01 su05 su1) model [m] [D] [S] [eirene]. Run from the root: python3 docs/research/reference_checks/published2/thermal_cavity.py su05 Shakhov 20 48"""
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "published"))
from common import K_B, M_D2, MODELS, T1, V1, Grid, density, dvm, law, line, reference_temperature  # noqa: E402

OMEGA, TREF, TC, TH = .81, 273.0, 263.0, 283.0
CASES = {"su01": np.sqrt(np.pi) / 2 / .1, "su05": np.sqrt(np.pi) / 2 / .5, "su1": np.sqrt(np.pi) / 2}
AT = np.array([.1, .2, .3, .4])


def run(case, model, m=20, D=48, S=None, omega=OMEGA, factor=1.0, tol=1e-6):
    delta = CASES[case]
    half = line(0, .5, m // 2, .4, 1)
    x = np.concatenate([half, 1 - half[-2::-1]])
    wall = lambda x: (TC + (TH - TC) * (1 - abs(2 * x - 1))) * T1 / TREF
    name = lambda x, y, nx, ny: (("gate" if ny < 0 and x == x0 else "wall"), f"{x:.6f}" if ny else "side")
    x0 = (x[1:] + x[:-1])[m // 4] / 2
    g = Grid(x, x, lambda x, y: True, name, D)
    T_wall = {f"{c:.6f}": wall(c) for c in (x[1:] + x[:-1]) / 2} | {"side": TC * T1 / TREF}
    target = density(delta * factor)
    n, s = target, None
    for it in range(8):
        solve = lambda start: dvm.solve(None, None, {"gate": {"n": n, "T": wall(x0)}}, rate=law(omega), absorbance={"gate": 1.0}, D=D, S=S, mesh=g.mesh, start=start, tol=tol, T_wall=T_wall, prandtl=MODELS[model]["prandtl"],
                                        es=MODELS[model].get("es", False), accelerate=delta > 3)
        try:
            s = solve(s)
        except RuntimeError:                                              # the earlier density was too far off: from nothing
            s = solve(None)
        mean = np.average(s["n"], weights=g.mesh.area) / target
        if abs(mean - 1) < 1e-5:
            break
        n /= mean
    return dict(grid=g, s=s, target=target, mean=mean, rounds=it + 1, T0=None)


def profiles(r, along, at, pos):
    """T, Pxy, qx, qy, ux, uy in units of T0, n0 k T0, n0 k T0 v0, v0 along the line at the positions pos. Linear between the centres of the squares (velocity, T: as the solver has it)."""
    g, s = r["grid"], r["s"]
    X, Y = (np.full_like(pos, at), pos) if along == "y" else (pos, np.full_like(pos, at))
    P = g.mesh.panels
    walls = np.array([T1 * (TC if P["segment"][i] == "side" else TC + (TH - TC) * (1 - abs(P["p0"][i, 0] + P["p1"][i, 0] - 1))) / TREF for i in range(len(P["label"]))])
    walls[P["label"] == "gate"] = np.nan
    n, ux, uy, T = g.fields(s, X, Y, reference_temperature(P, walls))
    a = g.mesh.area
    k = g.first                                                     # two triangles of a square
    u = s["u"]
    cell = lambda f: ((f[k] * a[k] + f[k + 1] * a[k + 1]) / (a[k] + a[k + 1]))
    n0 = r["target"]
    pxy = cell(s["stress"][:, 1] - s["n"] * u[:, 0] * u[:, 1]) * M_D2 / (n0 * K_B * T1)
    q = [cell(s["q"][:, i]) / (n0 * K_B * T1 * V1) for i in (0, 1)]
    c = (g.xs[1:] + g.xs[:-1]) / 2

    def at_points(f):                                                       # bilinear, continued as a straight line up to the wall
        i, j = np.clip(np.searchsorted(c, X) - 1, 0, len(c) - 2), np.clip(np.searchsorted(c, Y) - 1, 0, len(c) - 2)
        a, b = (X - c[i]) / (c[i + 1] - c[i]), (Y - c[j]) / (c[j + 1] - c[j])
        return f[j, i] * (1 - a) * (1 - b) + f[j, i + 1] * a * (1 - b) + f[j + 1, i] * (1 - a) * b + f[j + 1, i + 1] * a * b
    return dict(T=T / T1, Pxy=at_points(pxy), qx=at_points(q[0]), qy=at_points(q[1]), ux=ux / V1, uy=uy / V1)


def reference(case):
    """{(quantity, along, line): [(source, position, value)]}, everything in the units of profiles(). Su: fdm, dg. Jaiswal (Kn 1 only): fine and coarse velocity grid, dsmc."""
    f = np.load(HERE / "cavities.npz")
    out = {}
    for q in ("T", "Pxy", "qx", "qy", "ux", "uy"):
        for along in "xy":
            for i in range(4):
                k = f"thermal_su_{ {'su01': 'Kn01', 'su05': 'Kn05', 'su1': 'Kn1'}[case]}_{q}_{along}"
                out[q, along, i] = [("fdm", *f[k + "_fdm"][i].T), ("dg", *f[k + "_dg"][i].T)]
                if case == "su1":
                    # SI units there: argon of 6.63e-26 kg, viscosity 2.117e-5 Pa s at 273 K, H = 1 mm
                    v = np.sqrt(2 * K_B * 273 / 6.63e-26)
                    n0 = np.sqrt(np.pi) * 2.117e-5 / (6.63e-26 * v * 1e-3)
                    unit = {"T": 273.0, "Pxy": n0 * K_B * 273, "qx": n0 * K_B * 273 * v, "qy": n0 * K_B * 273 * v, "ux": v, "uy": v}[q]
                    name = {"T": "T", "Pxy": "Pxy", "qx": "Qx", "qy": "Qy", "ux": "Ux", "uy": "Uy"}[q]
                    out[q, along, i] += [(w, f[k][:, 0], f[k][:, 1] / unit) for w in ("fine", "coarse", "dsmc") if len(f[k := f"thermal_ja_{name}_{along}_{i}_{w}"])]
    return out


def compare(r, case):
    """Per quantity and source: rms and largest difference over all eight lines in percent of the largest value there (temperature: of the spread of the reference)."""
    ref = reference(case)
    diff, size = {}, {}
    for (q, along, i), sets in ref.items():
        for who, pos, val in sets:
            diff.setdefault((q, who), []).append(profiles(r, along, AT[i], pos)[q] - val)
            size.setdefault((q, who), []).append(val)
    out = {}
    for k, d in diff.items():
        d, v = np.concatenate(d), np.concatenate(size[k])
        scale = np.ptp(v) if k[0] == "T" else np.abs(v).max()
        out.setdefault(k[1], {})[k[0]] = [round(100 * float(np.sqrt((d**2).mean()) / scale), 2), round(100 * float(np.abs(d).max() / scale), 2)]
    return out


def mids(r):
    """A few plain numbers to follow the mesh with: temperature, heat flux and velocity at given points."""
    p = profiles(r, "x", .1, np.array([.1, .25, .4]))
    c = profiles(r, "y", .25, np.array([.05, .15, .35]))
    return dict(T=[round(float(v), 6) for v in p["T"]], qy=[round(float(v), 7) for v in p["qy"]], ux=[round(float(v) * 1e4, 4) for v in c["ux"]])


if __name__ == "__main__":
    case, model = sys.argv[1:3]
    m, D = (int(v) for v in (sys.argv[3:5] or (20, 48)))
    S = int(sys.argv[5]) if len(sys.argv) > 5 and sys.argv[5] != "-" else None
    e = "eirene" in sys.argv[6:]
    t = time.time()
    r = run(case, model, m, D, S, *((1.0, 1.37) if e else (OMEGA, 1.0)))
    print(json.dumps(dict(case=case, model=model + (" eirene" if e else ""), m=m, D=D, S=len(r["s"]["gates"]["gate"]["speed"]), cells=r["grid"].mesh.K, rounds=r["rounds"], mean=round(r["mean"], 6), sweeps=r["s"]["sweeps"], seconds=round(time.time() - t, 1), points=mids(r), rms_and_max_percent=compare(r, case))), flush=True)
