"""Plane shock wave: cold gas at Mach 2.05, 6.5 or 9 runs into hot gas (4.6 ... 26 times hotter downstream), argon. Density, temperature, velocity, normal stress, heat flux.
References (hot.npz, read_hot.py; references2.toml [hu], [su]): Boltzmann solutions of Hu & Cai (1910.09355; Mach 6.5 and 9, viscosity ~ T^0.722, with their DSMC) and Su et al. (1901.01865; Mach 9 with the same viscosity and
Mach 2.05 with T^0.81), and the density measured by Alsmeyer 1976 in the second paper. The two Boltzmann solutions at Mach 9 agree within 0.2 % rms of the density jump.
The solver is two-dimensional and has no mirrors: the shock stands in a wide strip whose sides are open gates that send in, at every place, the mixture of upstream and downstream gas (two Maxwellians) that has the density found on the middle line
and the right mass flow. The real distribution differs a little; the width H is varied to see that it does not matter. Lengths in mean free paths upstream (variable hard spheres). Profiles are shifted so that half the density jump is at x = 0, the references too.
model "groups": ES-BGK with temperature groups. Its hot groups have the cross section of real D2; upstream gas of 100 K is taken, there the viscosity of D2 follows T^0.722 best (rate -9 % at 1400 K, -19 % at 2600 K).
Arguments: case (hu65 hu90 su90 su205) model [cells along x] [H] [D] [S|-] [eirene]. Run from the root: python3 docs/research/reference_checks/published2/shock.py hu90 Shakhov 80 60"""
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "published"))
from common import K_B, M_D2, MODELS, RATE, Grid, dvm, groups, line  # noqa: E402
from collisions.gas import rate_d2  # noqa: E402

VHS = lambda w: (5 - 2 * w) * (7 - 2 * w) / (15 * np.sqrt(np.pi))
W = .5 + 2 / 9
# Mach number, exponent of the viscosity, delta per unit of length, domain
CASES = {"hu65": (6.5, W, VHS(W), -22, 14), "hu90": (9.0, W, VHS(W), -22, 14), "su90": (9.0, .81, np.sqrt(np.pi) / 2 / (5 * np.pi / 16), -32, 24), "su205": (2.05, .81, np.sqrt(np.pi) / 2 / (5 * np.pi / 16), -22, 26)}


def jump(M):
    """Downstream density, temperature and velocities (up, down) in units of the upstream density, temperature and sqrt(2 k T / m)."""
    r = 4 * M**2 / (M**2 + 3)
    u = M * np.sqrt(5 / 6)
    return r, (5 * M**2 - 1) * (M**2 + 3) / (16 * M**2), u, u / r


def run(case, model, m=80, H=60.0, D=48, S=None, omega=None, factor=1.0, tol=1e-5, rounds=12, goal=2e-4, still=0.0):
    M, w, delta, a, b = CASES[case]
    S = S or (16 if M < 3 else 40 if M < 7 else 56)                       # enough for the cold beam; the solver leaves it out of its own choice when T_max is below the temperature the beam would have if all its motion became heat
    omega = w if omega is None else omega
    r2, t2, u1, u2 = jump(M)
    Tu, R0 = (100.0, float(rate_d2(100.0))) if model == "groups" else (300.0, RATE)
    v = np.sqrt(2 * K_B * Tu / M_D2)
    n1 = delta * factor * v / R0
    rate = R0 if omega == 1 else (lambda T: R0 * (np.asarray(T) / Tu)**(1 - omega))
    s_ = np.linspace(-1, 1, m + 1)                                       # cells three times finer in the shock than at the ends
    xs = s_ + 2 * s_**3
    xs = np.where(xs < 0, xs / 3 * -a, xs / 3 * b)
    ys = np.array([0, .12, .3, .43, .5, .57, .7, .88, 1]) * H
    xc = (xs[1:] + xs[:-1]) / 2
    index = {round(float(x), 9): i for i, x in enumerate(xc)}
    g = Grid(xs, ys, lambda x, y: True, lambda x, y, nx, ny: (("gateleft" if nx < 0 else "gateright"),) * 2 if nx else (f"gate{index[round(float(x), 9)]}",) * 2, D)
    maxwell = lambda n, t, u: {"n": n * n1, "T": t * Tu, "V": np.array([u * v, 0, 0])}
    n = 1 + (r2 - 1) / (1 + np.exp(-xc / 1.0))
    s, history = None, []
    absorb = {f"gate{i}": 1.0 for i in range(m)} | {"gateleft": 1 - 1e-9, "gateright": 1.0}          # not exactly 1: the solver wants one surface with a temperature
    for it in range(rounds):
        down = np.clip((n - 1) / (1 - u2 / u1), 0, None)                      # n = a + b, a u1 + b u2 = u1
        up = n - down
        gates = {"gateleft": maxwell(1, 1, u1), "gateright": maxwell(r2, t2, u2)}
        gates |= {f"gate{i}": [maxwell(*x) for x in ((max(up[i], 0), 1, u1), (down[i], t2, u2), (still, 1, 0)) if x[0] > 1e-9] for i in range(m)}
        def solve(start):
            if model == "groups":
                return groups.solve(None, None, gates, rate=rate, zeta_pump=1.0, absorbance=absorb, D=D, S=S, S_hot=None, mesh=g.mesh, tol=max(tol, 1e-4), start=start)
            return dvm.solve(None, None, gates, rate=rate, absorbance=absorb, D=D, S=S, mesh=g.mesh, tol=tol, T_max=1.15 * t2 * Tu, start=start, prandtl=MODELS[model]["prandtl"], es=MODELS[model].get("es", False))
        try:
            s = solve(s)
        except RuntimeError:
            s = solve(None)
        f = middle(g, s, Tu, n1, v)
        x0 = centre(xc, f["rho"], r2)
        new = np.interp(xc + x0, xc, f["rho"], left=1, right=r2)                  # keep the shock in the middle of the strip
        history.append(float(np.abs(new - n).max() / (r2 - 1)))
        n = new
        if history[-1] < goal:
            break
    return dict(x=xc - x0, grid=g, s=s, rounds=it + 1, history=history, shift=x0, **f)


def middle(g, s, Tu, n1, v):
    """Profiles on the middle line (average over the two rows around it), units of the upstream gas: density, temperature, velocity, normal stress minus pressure (n1 k T1), heat flux (n1 k T1 v1)."""
    a, k = g.mesh.area, g.first
    j = k.shape[0] // 2
    k = k[j - 1:j + 1]
    mean = lambda f: (f[k] * a[k] + f[k + 1] * a[k + 1]).sum(0) / (a[k] + a[k + 1]).sum(0)
    heat = M_D2 / (3 * K_B)
    n, u, E = mean(s["n"]), mean(s["n"] * s["u"][:, 0]), mean(s["n"] * (s["T"] + heat * (s["u"]**2).sum(1)))
    u = u / n
    T = E / n - heat * u**2
    out = dict(rho=n / n1, T=T / Tu, u=u / v)
    if "stress" in s:
        out["P"] = (mean(s["stress"][:, 0]) * M_D2 - n * M_D2 * u**2 - n * K_B * T) / (n1 * K_B * Tu)
        out["q"] = mean(s["q"][:, 0]) / (n1 * K_B * Tu * v)
    return out


def centre(x, n, r2):
    i = np.argmax(n > (1 + r2) / 2)
    return float(np.interp((1 + r2) / 2, n[i - 1:i + 1], x[i - 1:i + 1]))


def reference(case):
    """{(source, quantity): (x, value)}, units as middle(), half the density jump at x = 0."""
    f = np.load(HERE / "hot.npz")
    M, w, delta, *_ = CASES[case]
    r2, t2, u1, u2 = jump(M)
    out = {}
    if case.startswith("hu"):
        key = f"shock_hu_Ma{case[2:]}_"
        rho0, v = 9.282e-6, np.sqrt(2 * K_B * 273.15 / 6.63e-26)
        p0 = rho0 * v**2 / 2
        for who, name in (("dsmc", "DSMC"), ("M10", "Boltzmann")):
            a = {q: f[key + q + "_" + who] for q in ("rho", "T", "q", "P")}
            x0 = centre(a["rho"][:, 0], a["rho"][:, 1] / rho0, r2)
            for q, u in (("rho", rho0), ("T", 273.15), ("q", p0 * v), ("P", p0)):
                out[name, q] = (a[q][:, 0] - x0, a[q][:, 1] / u)
    else:
        key = f"shock_su_Ma{case[2:]}_line"
        x0 = centre(f[key + "2"][:, 0], 1 + f[key + "2"][:, 1] * (r2 - 1), r2)
        for i, q, lo, hi in ((0, "u", u2, u1), (1, "T", 1, t2), (2, "rho", 1, r2)):
            a = f[f"{key}{i}"]
            out["Boltzmann", q] = (a[:, 0] - x0, lo + a[:, 1] * (hi - lo))
        a = f[key + ("3" if case == "su205" else "4")]
        x0 = centre(a[:, 0], 1 + a[:, 1] * (r2 - 1), r2)
        out["experiment", "rho"] = (a[:, 0] - x0, 1 + a[:, 1] * (r2 - 1))
    return out


def compare(r, case):
    """rms and largest difference in % of the jump (density, temperature, velocity) or of the largest value (stress, heat flux); thickness of the density profile (jump over steepest slope)."""
    r2, t2, u1, u2 = jump(CASES[case][0])
    size = dict(rho=r2 - 1, T=t2 - 1, u=u1 - u2)
    out = {}
    for (who, q), (x, y) in reference(case).items():
        if q not in r:
            continue
        keep = (x > r["x"][0]) & (x < r["x"][-1])
        d = np.interp(x[keep], r["x"], r[q]) - y[keep]
        s = size.get(q, np.abs(y).max())
        out.setdefault(who, {})[q] = [round(100 * float(np.sqrt((d**2).mean()) / s), 2), round(100 * float(np.abs(d).max() / s), 2)]
    return out


if __name__ == "__main__":
    case, model = sys.argv[1:3]
    m = int(sys.argv[3]) if len(sys.argv) > 3 else 80
    H = float(sys.argv[4]) if len(sys.argv) > 4 else 60.0
    D = int(sys.argv[5]) if len(sys.argv) > 5 else 48
    S = int(sys.argv[6]) if len(sys.argv) > 6 and sys.argv[6] != "-" else None
    e = "eirene" in sys.argv[7:]
    t = time.time()
    r = run(case, model, m, H, D, S, *((1.0, 1.37) if e else ()))
    r2, t2, u1, u2 = jump(CASES[case][0])
    mass = r["rho"] * r["u"] / u1
    print(json.dumps(dict(case=case, model=model + (" eirene" if e else ""), m=m, H=H, D=D, S=len(r["s"]["gates"]["gateleft"]["speed"]), cells=r["grid"].mesh.K, rounds=r["rounds"], history=[float("%.1e" % h) for h in r["history"]], seconds=round(time.time() - t, 1),
                          mass_flow=[round(float(mass.min()), 5), round(float(mass.max()), 5)], T_peak=round(float(r["T"].max() / t2), 4), T_at=[round(float(v), 4) for v in np.interp([-8, -4, -2, 0, 2], r["x"], r["T"])], rho_at=[round(float(v), 4) for v in np.interp([-4, -2, 2, 4], r["x"], r["rho"])],
                          rms_and_max_percent=compare(r, case))), flush=True)
