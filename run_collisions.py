"""Run a case file with collisions between the molecules (collisions/dvm.py), next to the result without them.

Usage:  python run_collisions.py [case.toml] [--prandtl 0.6667] [--directions 48] [--speeds 12] [--save]
Same case files as run.py; its [run] and [montecarlo] parts are not used. Walls have to be at 300 K.
--save writes summary.txt, fields.png and result.npz (fields per triangle, returning molecules per gate) to a new results folder.
"""
import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from collisions.dvm import solve
from radiosity.constants import K_B
from run import HERE, CaseError, load_case, new_results_dir


def run(case, prandtl=1.0, directions=48, speeds=12):
    """(without collisions, with collisions, summary)"""
    walls = case["T_wall"].values() if isinstance(case["T_wall"], dict) else [case["T_wall"]]
    back = case["T_reflect"].values() if isinstance(case["T_reflect"], dict) else [case["T_reflect"]]
    if any(t is not None and t != 300.0 for t in [*walls, *back]):
        raise CaseError("run_collisions.py: T_wall and T_reflect have to be 300 K")
    gates = {g: v for g, v in case["gates"].items() if len(v)}
    kw = dict(zeta_pump=case["zeta"], absorbance=case["absorbance"], D=directions, S=speeds)
    free = solve(case["geometry"], case["mesh_size"], gates, rate=0, **kw)
    full = solve(case["geometry"], case["mesh_size"], gates, mesh=free["mesh"], start=free, accelerate=True, prandtl=prandtl, **kw)
    area = full["mesh"].area
    lines = [f"{len(area)} triangles, {2 * directions} directions, {speeds} speeds, {'BGK' if prandtl == 1 else f'Shakhov, Pr {prandtl:.3f}'}",
             f"{'':28}{'no collisions':>15}{'collisions':>15}"]
    for k in full["fractions"]:
        lines.append(f"{'fraction ' + k:28}{free['fractions'][k]:15.4f}{full['fractions'][k]:15.4f}")
    for name, f in (("mean density [m^-3]", lambda s: s["n"]), ("mean pressure [Pa]", lambda s: s["n"] * K_B * s["T"]), ("mean temperature [K]", lambda s: s["T"])):
        lines.append(f"{name:28}{np.average(f(free), weights=area):15.4g}{np.average(f(full), weights=area):15.4g}")
    lines.append(f"{'particle balance - 1':28}{free['balance'] - 1:15.1e}{full['balance'] - 1:15.1e}")
    lines.append(f"{'time [s]':28}{free['time_solve']:15.1f}{full['time_solve']:15.1f}")
    return free, full, "\n".join(lines)


def figure(s):
    mesh = s["mesh"]
    fig, axes = plt.subplots(1, 3, figsize=(15, 5), layout="constrained")
    for ax, v, name in zip(axes, (s["n"], s["T"], np.hypot(*s["u"].T)), ("density [m$^{-3}$]", "temperature [K]", "speed [m/s]")):
        fig.colorbar(ax.tripcolor(*mesh.xy.T, mesh.tri, facecolors=v), ax=ax, label=name)
        ax.set(aspect="equal", xlabel="x [m]", ylabel="y [m]")
    return fig


def main(argv=None, root=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("case", nargs="?", default=HERE / "case.toml")
    ap.add_argument("--prandtl", type=float, default=1.0, help="1 = BGK (as EIRENE), 0.6667 = Shakhov (right heat conduction)")
    ap.add_argument("--directions", type=int, default=48, help="over half a turn")
    ap.add_argument("--speeds", type=int, default=12)
    ap.add_argument("--save", action="store_true")
    a = ap.parse_args(argv)
    _, full, text = run(load_case(Path(a.case)), a.prandtl, a.directions, a.speeds)
    print(text)
    if not a.save:
        return None
    d = new_results_dir(HERE if root is None else Path(root))
    (d / "summary.txt").write_text(text + "\n", encoding="utf-8")
    (d / "case.toml").write_bytes(Path(a.case).read_bytes())
    fig = figure(full)
    fig.savefig(d / "fields.png", dpi=120)
    plt.close(fig)
    gates = {f"{g}_{k}": v for g, r in full["gates"].items() for k, v in r.items()}
    np.savez_compressed(d / "result.npz", nodes=full["mesh"].xy, triangles=full["mesh"].tri, n=full["n"], u=full["u"], T=full["T"], q=full["q"], **gates)
    print(f"saved to {d}")
    return d


if __name__ == "__main__":
    try:
        main()
    except CaseError as e:
        sys.exit(str(e))
