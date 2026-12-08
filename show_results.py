"""Run the deterministic model and show the results.

Usage:  python show_results.py [--mesh 0.01] [--zeta 0.3] [--n 1e19] [--T 300]
                               [--V 600 -600 300] [--T_wall 300] [--save results.png]
The same gate Maxwellian (n [m^-3], T [K], drift V [m/s]) is used at both gates.
Prints the pumped and leaving fractions. Plots the arriving flux Phi and the emitted
flux J [m^-2 s^-1]: left, drawn on the box outline (colour = flux); right, one plot
per side of the box against x or y.
"""
import argparse

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize

from radiosity.solver import run_model


SIDES = {  # name: (which end-point coordinate is fixed, its value as fraction of box, axis label)
    "top (gates + wall)": (1, 1.0, "x [m]"), "right wall": (0, 1.0, "y [m]"),
    "left wall": (0, 0.0, "y [m]"), "bottom (pump)": (1, 0.0, "x [m]"),
}


def _side_mask(p, fixed, frac):
    """Panels whose two end points both lie on the given box side."""
    size = max(p["p0"][:, fixed].max(), p["p1"][:, fixed].max())
    on = lambda q: np.abs(q[:, fixed] - frac * size) < 1e-12
    return on(p["p0"]) & on(p["p1"])


def plot_box_map(r, key, ax, norm):
    """The box outline, each panel coloured by flux r[key] [m^-2 s^-1]."""
    p = r["panels"]
    segs = np.stack([p["p0"], p["p1"]], axis=1)
    lc = LineCollection(segs, array=r[key], cmap="Blues", norm=norm, linewidths=9,
                        capstyle="butt")
    ax.add_collection(lc)
    for g in ("gate1", "gate2"):
        m = p["label"] == g
        xm = 0.5 * (p["p0"][m, 0].min() + p["p1"][m, 0].max())
        ax.text(xm, p["p0"][m, 1].max() + 0.03, g.replace("gate", "gate "), ha="center")
    ax.text(0.25, -0.05, "pump", ha="center", va="top")
    ax.set_xlim(-0.05, 0.55)
    ax.set_ylim(-0.1, 0.6)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title({"Phi": r"arriving flux  $\Phi$", "J": "emitted flux  $J$"}[key])
    return lc


def plot_side(r, name, ax, mc=None):
    """Phi and J [m^-2 s^-1] along one side of the box against x or y [m].

    mc: optional TPMC result (run_tpmc dict) on the same panels, drawn as points with
    error bars: Phi everywhere, J on the pump (on walls J = Phi, on gates J = 0).
    """
    p = r["panels"]
    fixed, frac, xlabel = SIDES[name]
    m = _side_mask(p, fixed, frac)
    # panel edges along the side, sorted, so each panel is drawn as a constant step
    lo = np.minimum(p["p0"][m, 1 - fixed], p["p1"][m, 1 - fixed])
    order = np.argsort(lo)
    edges = np.append(lo[order], max(p["p0"][m, 1 - fixed].max(), p["p1"][m, 1 - fixed].max()))
    for g in ("gate1", "gate2"):
        gm = m & (p["label"] == g)
        if gm.any():
            lo = min(p["p0"][gm, 1 - fixed].min(), p["p1"][gm, 1 - fixed].min())
            hi = max(p["p0"][gm, 1 - fixed].max(), p["p1"][gm, 1 - fixed].max())
            ax.axvspan(lo, hi, color="#e6e6e6", lw=0)
            ax.text(0.5 * (lo + hi), 0.03, g.replace("gate", "gate "), ha="center",
                    transform=ax.get_xaxis_transform())
    ax.stairs(r["Phi"][m][order], edges, baseline=None, color="#222222", lw=2.5, label=r"arriving  $\Phi$")
    ax.stairs(r["J"][m][order], edges, baseline=None, color="#257de0", lw=1.5, ls="--", label="emitted  $J$")
    if mc is not None:
        L = p["length"][m][order]
        mid = 0.5 * (edges[:-1] + edges[1:])
        ax.errorbar(mid, mc["arriving"][m][order] / L, yerr=mc["arriving_err"][m][order] / L,
                    fmt="o", ms=3.5, mfc="white", color="#222222", elinewidth=1, label=r"MC  $\Phi$")
        pump = p["label"][m][order] == "pump"
        if pump.any():
            ax.errorbar(mid[pump], mc["emitted"][m][order][pump] / L[pump],
                        yerr=mc["emitted_err"][m][order][pump] / L[pump],
                        fmt="s", ms=3.5, mfc="white", color="#257de0", elinewidth=1, label="MC  $J$")
    ax.set_title(name)
    ax.set_xlabel(xlabel)
    ax.set_xlim(0, 0.5)
    ax.grid(color="#eeeeee", lw=0.6)


def plot_results(r, mc=None):
    """Figure: coloured box maps of Phi and J (left), one flux plot per side (right).
    With mc (run_tpmc result on the same panels) the side plots also show MC points."""
    fig = plt.figure(figsize=(14, 7.5), layout="constrained")
    gs = fig.add_gridspec(2, 3, width_ratios=[1, 1.3, 1.3])
    norm = Normalize(vmin=0, vmax=r["Phi"].max())
    for row, key in enumerate(("Phi", "J")):
        lc = plot_box_map(r, key, fig.add_subplot(gs[row, 0]), norm)
    fig.colorbar(lc, ax=fig.axes[:2], shrink=0.6, label="flux [m$^{-2}$ s$^{-1}$]")
    side_axes = [fig.add_subplot(gs[i, j]) for i, j in ((0, 1), (0, 2), (1, 1), (1, 2))]
    for ax, name in zip(side_axes, SIDES):
        plot_side(r, name, ax, mc)
        ax.set_ylim(0, 1.05 * r["Phi"].max())
    for ax in (side_axes[0], side_axes[2]):
        ax.set_ylabel("flux [m$^{-2}$ s$^{-1}$]")
    side_axes[0].legend(frameon=False, loc="lower center")
    if mc is not None:
        side_axes[3].legend(frameon=False, loc="lower center", ncol=2)
    return fig


def case_parser(description=None):
    """Command-line options shared by show_results.py and compare.py."""
    ap = argparse.ArgumentParser(description=description)
    ap.add_argument("--mesh", type=float, default=0.01, help="panel size [m]")
    ap.add_argument("--zeta", type=float, default=0.3, help="pump capture probability")
    ap.add_argument("--n", type=float, default=1e19, help="gate density [m^-3]")
    ap.add_argument("--T", type=float, default=300.0, help="gate temperature [K]")
    ap.add_argument("--V", type=float, nargs=3, default=[0.0, 0.0, 0.0], help="gate drift [m/s]")
    ap.add_argument("--T_wall", type=float, default=300.0, help="wall and pump temperature [K]")
    ap.add_argument("--save", help="save the figure to this file instead of showing it")
    return ap


def gates_from_args(a):
    """Same Maxwellian (n, T, V) at both gates, from parsed case_parser options."""
    comp = {"n": a.n, "T": a.T, "V": np.array(a.V)}
    return {"gate1": [comp], "gate2": [dict(comp)]}


def describe_case(a, n_panels):
    return (f"panels: {n_panels}, mesh {a.mesh} m, zeta {a.zeta}, T_wall {a.T_wall:g} K, "
            f"gate n {a.n:g} m^-3, "
            f"T {a.T:g} K, V {a.V} m/s")


if __name__ == "__main__":
    a = case_parser().parse_args()
    r = run_model(a.mesh, a.zeta, gates_from_args(a), T_wall=a.T_wall)

    total = sum(r["inflow"].values())
    print(describe_case(a, len(r["J"])))
    print(f"{'':10s}{'rate [1/(s m)]':>16s}{'fraction':>10s}")
    print(f"{'inflow':10s}{total:16.4e}{1.0:10.4f}")
    print(f"{'pumped':10s}{r['pumped']:16.4e}{r['pumped_fraction']:10.4f}")
    for g in r["leaving"]:
        print(f"{'out ' + g:10s}{r['leaving'][g]:16.4e}{r['leaving_fraction'][g]:10.4f}")

    fig = plot_results(r)
    if a.save:
        fig.savefig(a.save, dpi=120)
    else:
        plt.show()
