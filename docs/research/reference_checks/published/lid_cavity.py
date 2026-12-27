"""Cavity with a moving lid, u = U sin^2(pi x / L): density, velocity, temperature, shear stress against the deterministic hard-sphere Boltzmann solution (Roohi 2026, see references.toml [cavity]).
The solver knows no moving walls. The lid is therefore made of one fully absorbing gate per panel that sends in a Maxwellian at the wall temperature with the lid's velocity; the density of each
is iterated until as much comes out as goes in. That is exactly a diffuse moving wall. Then the mean density is set to the wanted rarefaction.
Arguments: case (d01 d1 d10 f1 f2) model [m] [D] [S] [eirene] [factor]. Run from the root: python3 docs/research/reference_checks/published/lid_cavity.py d1 BGK 24 48"""
import json
import sys
import time

import numpy as np

from common import GROUPS, HERE, MODELS, T1, V1, Grid, density, dvm, law, line, linear, solve_groups

CASES = {"d01": (.1, .05), "d1": (1.0, .05), "d10": (10.0, .05), "f1": (1.0, .5), "f2": (1.0, 1.0)}          # delta, U / sqrt(2 k T / m)


def run(case, model, m=24, D=48, S=None, omega=.5, factor=1.0, tol=1e-7, goal=1e-6, shape=lambda x: np.sin(np.pi * x)**2):
    """case: a name in CASES or (delta, U); shape: lid speed over x, relative to U."""
    delta, U = CASES[case] if isinstance(case, str) else case
    x = line(0, 1, m, .3, .3)
    g = Grid(x, x, lambda x, y: True, lambda x, y, nx, ny: (f"gate{x:.9f}",) * 2 if ny > 0 else ("wall", "wall"), D)
    P = g.mesh.panels
    lid = np.flatnonzero(P["label"] != "wall")
    names, xl, length = P["label"][lid], (P["p0"][lid, 0] + P["p1"][lid, 0]) / 2, P["length"][lid]
    target = density(delta * factor)
    speed = U * V1 * shape(xl)
    z, s, Z, G, inner = np.ones(m), None, [], [], 0
    for it in range(60):
        gates = {k: {"n": target * a, "T": T1, "V": np.array([v, 0, 0])} for k, a, v in zip(names, z, speed)}
        s = solve_groups(model, gates, omega, zeta_pump=1.0, D=D, S=S, mesh=g.mesh, start=s) if model in GROUPS else dvm.solve(None, None, gates, rate=law(omega), zeta_pump=1.0, D=D, S=S, mesh=g.mesh, start=s, tol=tol,
                      prandtl=MODELS[model]["prandtl"], es=MODELS[model].get("es", False), T_max=T1 * (1 + 2 / 3 * U**2), accelerate=delta > 3)
        inner += s["sweeps"]
        out = np.array([s["fractions"][k] for k in names]) * s["inflow"]
        mean = np.average(s["n"], weights=g.mesh.area) / target
        into = z * length * s["inflow"] / (z * length).sum()                 # as the solver has it with this many directions
        new = z * out / into / mean
        err = np.abs(new / z - 1).max()
        if err < (1e-4 if model in GROUPS else goal):
            break
        Z.append(z); G.append(new)                         # Anderson acceleration over the last six rounds
        Z, G = Z[-6:], G[-6:]
        if len(Z) > 1:
            F = np.array(G) - np.array(Z)
            c = np.linalg.lstsq((F[1:] - F[:-1]).T, F[-1], rcond=1e-10)[0]
            new = G[-1] - c @ (np.array(G)[1:] - np.array(G)[:-1])
        z = np.maximum(new, .2 * z)
    return dict(grid=g, s=linear(s, g.mesh, T1), T0=T1, n1=target, U=U, rounds=it + 1, error=err, sweeps=inner, lid=z)


def scaled(r, x, y, dx, dy):
    """(q - rest) / U as in the data: density to the mean, velocities to sqrt(R T0), temperature to T0."""
    n, u, v, T = r["grid"].averages(r["s"], x, y, dx, dy, r["T0"])
    U = r["U"] * np.sqrt(2)
    return np.array([(n / r["n1"] - 1) / U, u / V1 * np.sqrt(2) / U, v / V1 * np.sqrt(2) / U, (T / T1 - 1) / U])


def compare(r, case, file="cavity.npz", who="reference"):
    """rms and largest difference over the 20 x 20 blocks and along both centre lines, in percent of the largest value of that quantity in the reference (velocities: of the lid speed)."""
    f = np.load(HERE / file)
    c = (np.arange(20) + .5) / 20
    fine = (np.arange(80) + .5) / 80
    sets = {"blocks": (scaled(r, *np.meshgrid(c, c), .05 * np.ones((20, 20)), .05 * np.ones((20, 20))), f[f"{case}_{who}_blocks"]),
            "x=1/2": (scaled(r, .5 + 0 * fine, fine, .025 + 0 * fine, .0125 + 0 * fine), f[f"{case}_{who}_x_half"]), "y=1/2": (scaled(r, fine, .5 + 0 * fine, .0125 + 0 * fine, .025 + 0 * fine), f[f"{case}_{who}_y_half"])}
    top = np.abs(sets["blocks"][1]).reshape(len(f[f"{case}_{who}_blocks"]), -1).max(1)
    out = {k: {q: [round(100 * float(np.sqrt(((a[i] - b[i])**2).mean()) / s), 3), round(100 * float(np.abs(a[i] - b[i]).max() / s), 3)] for i, (q, s) in enumerate((("n", top[0]), ("ux", 1), ("uy", 1), ("T", top[3])))} for k, (a, b) in sets.items()}
    return out, float(sets["x=1/2"][0][1].min()), float(sets["x=1/2"][1][1].min()), sets


if __name__ == "__main__":
    case, model = sys.argv[1:3]
    m, D = (int(x) for x in (sys.argv[3:5] or (24, 48)))
    S = int(sys.argv[5]) if len(sys.argv) > 5 and sys.argv[5] != "-" else None
    omega = 1.0 if "eirene" in sys.argv[6:] else .5
    factor = next((float(a) for a in sys.argv[6:] if a != "eirene"), 1.0)
    t = time.time()
    r = run(case, model, m, D, S, omega, factor)
    d, u, u_ref, sets = compare(r, case)
    back = lambda p: round(float(np.maximum(-p[1], 0).mean()), 7)                # flow of the vortex against the direction of the lid, through the middle: smoother than the smallest velocity
    res = dict(vortex=back(sets["x=1/2"][0]), vortex_reference=back(sets["x=1/2"][1]), case=case, model=model, m=m, D=D, S=len(next(iter(r["s"]["gates"].values()))["speed"]), omega=omega, factor=factor, ux_min=round(u, 6), ux_min_reference=round(u_ref, 6), rounds=r["rounds"], error=float("%.1e" % r["error"]), balance=round(float(r["s"]["balance"]), 6),
               cells=r["s"]["mesh"].K, sweeps=r["sweeps"], seconds=round(time.time() - t, 1), rms_and_max_percent=d)
    if (HERE / "cavity_bgk.npz").exists() and f"{case}_ref_blocks" in np.load(HERE / "cavity_bgk.npz"):
        d, u, u_ref, _ = compare(r, case, "cavity_bgk.npz", "ref")
        res.update(ux_min_bgk=round(u_ref, 6), against_bgk=d)
    print(json.dumps(res), flush=True)
