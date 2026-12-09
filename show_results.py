"""Run the deterministic model and show the results.

Usage:  python show_results.py [--mesh 0.01] [--zeta 0.3] [--n 1e19] [--T 300]
                               [--V 600 -600 300] [--T_wall 300] [--geometry file.toml]
                               [--save results.png]
The same gate Maxwellian (n [m^-3], T [K], drift V [m/s]) is used at every gate.
Prints the pumped and leaving fractions. Plots the arriving flux Phi and the emitted
flux J [m^-2 s^-1]: left, drawn on the boundary (colour = flux); right, one plot per
boundary segment against the distance along it. --geometry geometries/xxx.toml for
another shape (default: the box); the Maxwellian is then used at all its gates.
"""
import argparse

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize

from radiosity.geometry import box_geometry, load_geometry, segment_names
from radiosity.solver import run_model


def label_positions(panels, offset):
    """Per segment name: (x, y) [m] just outside the boundary at the middle of the
    segment (its panel at half its length), offset [m] along the outward normal."""
    out = {}
    for name in dict.fromkeys(panels["segment"]):
        i = np.flatnonzero(panels["segment"] == name)
        mid = np.searchsorted(np.cumsum(panels["length"][i]), 0.5 * panels["length"][i].sum())
        k = i[min(mid, len(i) - 1)]
        out[name] = 0.5 * (panels["p0"][k] + panels["p1"][k]) - offset * panels["normal"][k]
    return out


def bounding_box(panels, pad):
    """(x_lo, x_hi), (y_lo, y_hi) [m] of the boundary, widened by pad times its size."""
    ends = np.concatenate([panels["p0"], panels["p1"]])
    lo, hi = ends.min(axis=0), ends.max(axis=0)
    d = pad * (hi - lo).max()
    return (lo[0] - d, hi[0] + d), (lo[1] - d, hi[1] + d)


def plot_boundary_map(r, key, ax, norm):
    """The boundary, each panel coloured by flux r[key] [m^-2 s^-1], segment names
    just outside."""
    p = r["panels"]
    segs = np.stack([p["p0"], p["p1"]], axis=1)
    lc = LineCollection(segs, array=r[key], cmap="Blues", norm=norm, linewidths=6,
                        capstyle="butt")
    ax.add_collection(lc)
    (x0, x1), (y0, y1) = bounding_box(p, 0.15)
    for name, (x, y) in label_positions(p, 0.07 * max(x1 - x0, y1 - y0)).items():
        ax.text(x, y, name, ha="center", va="center", fontsize=8)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title({"Phi": r"arriving flux  $\Phi$", "J": "emitted flux  $J$"}[key])
    return lc


def plot_segment(r, name, ax, mc=None):
    """Phi and J [m^-2 s^-1] along one boundary segment against the distance [m] from
    its first point (pieces of a segment that come back later are drawn apart).

    mc: optional TPMC result (run_tpmc dict) on the same panels, drawn as points with
    error bars: Phi everywhere, J on the pump (on walls J = Phi, on gates J = 0).
    """
    p = r["panels"]
    i = np.flatnonzero(p["segment"] == name)          # boundary order
    x0 = p["s0"][i] - p["s0"][i[0]]
    x1 = p["s1"][i] - p["s0"][i[0]]
    cut = np.flatnonzero(np.abs(x0[1:] - x1[:-1]) > 1e-12) + 1
    for k, run in enumerate(np.split(np.arange(len(i)), cut)):
        edges = np.append(x0[run], x1[run[-1]])
        ax.stairs(r["Phi"][i[run]], edges, baseline=None, color="#222222", lw=2.5,
                  label=r"arriving  $\Phi$" if k == 0 else None)
        ax.stairs(r["J"][i[run]], edges, baseline=None, color="#257de0", lw=1.5, ls="--",
                  label="emitted  $J$" if k == 0 else None)
    if mc is not None:
        L, mid = p["length"][i], 0.5 * (x0 + x1)
        ax.errorbar(mid, mc["arriving"][i] / L, yerr=mc["arriving_err"][i] / L,
                    fmt="o", ms=3.5, mfc="white", color="#222222", elinewidth=1, label=r"MC  $\Phi$")
        pump = p["label"][i] == "pump"
        if pump.any():
            ax.errorbar(mid[pump], mc["emitted"][i][pump] / L[pump],
                        yerr=mc["emitted_err"][i][pump] / L[pump],
                        fmt="s", ms=3.5, mfc="white", color="#257de0", elinewidth=1, label="MC  $J$")
    role = p["label"][i[0]] if p["label"][i[0]] in ("pump", "wall") else "gate"
    ax.set_title(name if name == role else f"{name} ({role})")
    ax.set_xlabel("distance along the segment [m]")
    ax.set_xlim(0, x1[-1])
    ax.grid(color="#eeeeee", lw=0.6)


def plot_results(r, mc=None):
    """Figure: boundary maps of Phi and J (left), one flux plot per segment (right).
    With mc (run_tpmc result on the same panels) the segment plots also show MC points."""
    names = list(dict.fromkeys(r["panels"]["segment"]))
    R = -(-len(names) // 2)                           # rows of segment plots, two per row
    fig = plt.figure(figsize=(14, 2.6 * R + 1.5), layout="constrained")
    gs = fig.add_gridspec(2 * R, 3, width_ratios=[1, 1.2, 1.2])
    norm = Normalize(vmin=0, vmax=r["Phi"].max())
    maps = [fig.add_subplot(gs[:R, 0]), fig.add_subplot(gs[R:, 0])]
    for ax, key in zip(maps, ("Phi", "J")):
        lc = plot_boundary_map(r, key, ax, norm)
    fig.colorbar(lc, ax=maps, shrink=0.6, label="flux [m$^{-2}$ s$^{-1}$]")
    seg_axes = [fig.add_subplot(gs[2 * (k // 2):2 * (k // 2) + 2, 1 + k % 2]) for k in range(len(names))]
    for ax, name in zip(seg_axes, names):
        plot_segment(r, name, ax, mc)
        ax.set_ylim(0, 1.05 * r["Phi"].max())
    for ax in seg_axes[::2]:
        ax.set_ylabel("flux [m$^{-2}$ s$^{-1}$]")
    seg_axes[0].legend(frameon=False, loc="lower center", ncol=2 if mc is not None else 1)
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
    ap.add_argument("--geometry", help="geometry file (default: the 0.5 m box)")
    ap.add_argument("--save", help="save the figure to this file instead of showing it")
    return ap


def geometry_from_args(a):
    """The geometry of --geometry, or the box."""
    return box_geometry() if a.geometry is None else load_geometry(a.geometry)


def gates_from_args(a, geometry):
    """Same Maxwellian (n, T, V) at every gate of the geometry, from case_parser options."""
    return {g: [{"n": a.n, "T": a.T, "V": np.array(a.V)}] for g in segment_names(geometry, "gate")}


def describe_case(a, n_panels):
    return (f"panels: {n_panels}, mesh {a.mesh} m, zeta {a.zeta}, T_wall {a.T_wall:g} K, "
            f"gate n {a.n:g} m^-3, "
            f"T {a.T:g} K, V {a.V} m/s")


if __name__ == "__main__":
    a = case_parser().parse_args()
    geometry = geometry_from_args(a)
    r = run_model(a.mesh, a.zeta, gates_from_args(a, geometry), T_wall=a.T_wall, geometry=geometry)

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
