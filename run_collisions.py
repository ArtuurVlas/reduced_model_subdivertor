"""Run a case file with collisions between the molecules (collisions/model.py), next to the result without them.

Usage:  python run_collisions.py [case.toml] [--collisions real|eirene] [--directions 48] [--speeds 12] [--save]
real (default): the standard model, ES-BGK with the measured viscosity of D2 and temperature groups. eirene: as EIRENE does, to compare with it (the default before version 2).
Same case files as run.py; its [run] and [montecarlo] parts are not used.
--save writes summary.txt, fields.png and result.npz (fields per triangle, returning molecules per gate) to a new results folder.
"""
import argparse
import sys
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from collisions import model
from radiosity.constants import K_B
from run import HERE, CaseError, load_case, new_results_dir


def run(case, collisions="real", directions=48, speeds=None):
    """(without collisions, with collisions, summary). speeds: default 12, for "real" as many as the temperatures ask for"""
    gates = {g: v for g, v in case["gates"].items() if len(v)}
    kw = dict(zeta_pump=case["zeta"], absorbance=case["absorbance"], T_wall=case["T_wall"], T_reflect=case["T_reflect"], D=directions)
    t0 = time.perf_counter()
    free = model.solve(case["geometry"], case["mesh_size"], gates, collisions="none", S=speeds or 12, **kw)
    t1 = time.perf_counter()
    full = model.solve(case["geometry"], case["mesh_size"], gates, collisions=collisions, mesh=free["mesh"], S=speeds if collisions == "real" else speeds or 12, **kw)
    t2 = time.perf_counter()
    name = f"standard model (ES-BGK, viscosity of D2), {len(full['groups'])} temperature group(s)" if collisions == "real" else "BGK with EIRENE's rate"
    area = full["mesh"].area
    lines = [f"{len(area)} triangles, {2 * directions} directions, {name}",
             f"{'':28}{'no collisions':>15}{'collisions':>15}"]
    for k in full["fractions"]:
        lines.append(f"{'fraction ' + k:28}{free['fractions'][k]:15.4f}{full['fractions'][k]:15.4f}")
    for name, f in (("mean density [m^-3]", lambda s: s["n"]), ("mean pressure [Pa]", lambda s: s["n"] * K_B * s["T"]), ("mean temperature [K]", lambda s: s["T"])):
        lines.append(f"{name:28}{np.average(f(free), weights=area):15.4g}{np.average(f(full), weights=area):15.4g}")
    lines.append(f"{'particle balance - 1':28}{free['balance'] - 1:15.1e}{full['balance'] - 1:15.1e}")
    lines.append(f"{'time [s]':28}{t1 - t0:15.1f}{t2 - t1:15.1f}")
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
    ap.add_argument("--collisions", choices=("real", "eirene"), default="real", help="real: standard model; eirene: as EIRENE, to compare with it")
    ap.add_argument("--directions", type=int, default=48, help="over half a turn")
    ap.add_argument("--speeds", type=int, default=None, help="default 12; standard model: chosen from the temperatures")
    ap.add_argument("--save", action="store_true")
    a = ap.parse_args(argv)
    _, full, text = run(load_case(Path(a.case)), a.collisions, a.directions, a.speeds)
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
    np.savez_compressed(d / "result.npz", nodes=full["mesh"].xy, triangles=full["mesh"].tri, n=full["n"], u=full["u"], T=full["T"], **({"q": full["q"]} if "q" in full else {}), **gates)
    print(f"saved to {d}")
    return d


if __name__ == "__main__":
    try:
        main()
    except CaseError as e:
        sys.exit(str(e))
