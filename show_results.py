"""Run the deterministic model and show the results.

Usage:  python show_results.py [--mesh 0.01] [--zeta 0.3] [--n 1e19] [--T 300]
                               [--V 600 -600 300] [--save results.png]
The same gate Maxwellian (n [m^-3], T [K], drift V [m/s]) is used at both gates.
Prints the pumped and leaving fractions and plots the arriving flux Phi and the
emitted flux J [m^-2 s^-1] per panel along the boundary (counter-clockwise from the
bottom-left corner).
"""
import argparse

import matplotlib.pyplot as plt
import numpy as np

from show_mesh import COLOURS
from solver import run_model


def plot_fluxes(r, ax):
    """Phi and J per panel vs arc length s [m], panels coloured by label."""
    p = r["panels"]
    s_mid = 0.5 * (p["s0"] + p["s1"])
    ax.step(s_mid, r["Phi"], where="mid", color="#222222", lw=1.5, label="arriving  Phi")
    ax.step(s_mid, r["J"], where="mid", color="#257de0", lw=1.5, label="emitted  J")
    for name, colour in COLOURS.items():
        for i in np.where(p["label"] == name)[0]:
            ax.axvspan(p["s0"][i], p["s1"][i], color=colour, alpha=0.12, lw=0)
    for s, text in [(0.25, "pump"), (0.75, "right wall"), (1.25, "top"), (1.75, "left wall")]:
        ax.text(s, 1.0, text, transform=ax.get_xaxis_transform(), ha="center", va="bottom")
    ax.set_xlabel("arc length along the boundary s [m]")
    ax.set_ylabel("flux [m$^{-2}$ s$^{-1}$]")
    ax.set_xlim(0, p["s1"][-1])
    ax.set_ylim(bottom=0)
    ax.legend(frameon=False, loc="lower left")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mesh", type=float, default=0.01, help="panel size [m]")
    ap.add_argument("--zeta", type=float, default=0.3, help="pump capture probability")
    ap.add_argument("--n", type=float, default=1e19, help="gate density [m^-3]")
    ap.add_argument("--T", type=float, default=300.0, help="gate temperature [K]")
    ap.add_argument("--V", type=float, nargs=3, default=[0.0, 0.0, 0.0], help="gate drift [m/s]")
    ap.add_argument("--save", help="save the figure to this file instead of showing it")
    a = ap.parse_args()

    comp = [{"n": a.n, "T": a.T, "V": np.array(a.V)}]
    r = run_model(a.mesh, a.zeta, {"gate1": comp, "gate2": list(comp)})

    total = sum(r["inflow"].values())
    print(f"panels: {len(r['J'])}, mesh {a.mesh} m, zeta {a.zeta}, gate n {a.n:g} m^-3, "
          f"T {a.T:g} K, V {a.V} m/s")
    print(f"{'':10s}{'rate [1/(s m)]':>16s}{'fraction':>10s}")
    print(f"{'inflow':10s}{total:16.4e}{1.0:10.4f}")
    print(f"{'pumped':10s}{r['pumped']:16.4e}{r['pumped_fraction']:10.4f}")
    for g in r["leaving"]:
        print(f"{'out ' + g:10s}{r['leaving'][g]:16.4e}{r['leaving_fraction'][g]:10.4f}")

    fig, ax = plt.subplots(figsize=(10, 4.5))
    plot_fluxes(r, ax)
    fig.tight_layout()
    if a.save:
        fig.savefig(a.save, dpi=120)
    else:
        plt.show()
