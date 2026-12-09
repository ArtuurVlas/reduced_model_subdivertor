"""Run the deterministic model and map the gas state inside the gas.

Usage:  python show_moments.py [--mesh 0.01] [--zeta 0.3] [--n 1e19] [--T 300]
                               [--V 600 -600 300] [--T_wall 300] [--geometry file.toml]
                               [--save moments.png]
Same options as show_results.py. Prints n, u, T, p at the geometry's probe point and draws four
maps on the interior mesh: density n [m^-3], pressure p = n k T [Pa], kinetic
temperature T [K] (colours centred on the mean wall temperature) and flow speed |u|
[m/s] with arrows for the in-plane flow direction.
"""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from matplotlib.tri import Triangulation

from radiosity.moments import moments, moments_on_mesh
from radiosity.solver import run_model
from radiosity.visibility import inside_polygon
from radiosity.walls import mean_wall_temperature
from show_results import (bounding_box, case_parser, describe_case, gates_from_args,
                          geometry_from_args, label_positions)


def draw_outline(ax, panels):
    """Boundary outline; gates drawn as gaps with a label, pump as a thick line."""
    # one continuous line per run of consecutive panels with the same label
    # (panels are ordered counter-clockwise, so runs are contiguous along the boundary)
    lab = panels["label"]
    start = np.flatnonzero(np.r_[True, lab[1:] != lab[:-1]])
    for a, b in zip(start, np.r_[start[1:], len(lab)]):
        if lab[a] in ("wall", "pump"):
            xy = np.vstack([panels["p0"][a:b], panels["p1"][b - 1]])
            ax.plot(xy[:, 0], xy[:, 1], color="#222222", lw=4 if lab[a] == "pump" else 1.5,
                    solid_capstyle="butt", solid_joinstyle="miter")
    (x0, x1), (y0, y1) = bounding_box(panels, 0.08)
    for name, (x, y) in label_positions(panels, 0.035 * max(x1 - x0, y1 - y0)).items():
        if not (panels["label"][panels["segment"] == name][0] == "wall"):   # gates and pump
            ax.text(x, y, name, ha="center", va="center", fontsize=9)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect("equal")
    ax.axis("off")


def plot_moments(r, m, n_arrows=10):
    """Four maps from a run_model result r and its moments_on_mesh dict m."""
    tri = Triangulation(m["nodes"][:, 0], m["nodes"][:, 1], m["triangles"])
    speed = np.linalg.norm(m["u"][:, :2], axis=1)
    fig, axes = plt.subplots(2, 2, figsize=(11, 10), layout="constrained")
    maps = [(axes[0, 0], m["n"], "density  $n$ [m$^{-3}$]", "Blues", None),
            (axes[0, 1], m["p"], "pressure  $p = n k T$ [Pa]", "Greens", None),
            (axes[1, 0], m["T"], "temperature  $T$ [K]", "RdBu_r", None),
            (axes[1, 1], speed, "in-plane flow speed  $|u|$ [m/s]", "Purples", None)]
    for ax, val, title, cmap, _ in maps:
        norm = None
        if cmap == "RdBu_r":                 # centred on the mean wall temperature
            t0 = mean_wall_temperature(r["panels"], r["T_panel"])
            span = max(np.abs(val - t0).max(), 1e-3)
            norm = TwoSlopeNorm(t0, t0 - span, t0 + span)
        cs = ax.tricontourf(tri, val, levels=20, cmap=cmap, norm=norm)
        fig.colorbar(cs, ax=ax, shrink=0.8)
        draw_outline(ax, r["panels"])
        ax.set_title(title)
    # flow arrows at the cell centres of an n_arrows x n_arrows grid over the bounding
    # box, at the centres inside the gas
    (x0, x1), (y0, y1) = bounding_box(r["panels"], 0.0)
    c = (np.arange(n_arrows) + 0.5) / n_arrows
    X, Y = np.meshgrid(x0 + c * (x1 - x0), y0 + c * (y1 - y0))
    xy = np.column_stack([X.ravel(), Y.ravel()])
    xy = xy[inside_polygon(xy, r["panels"])[0]]
    q = moments(xy, r)
    axes[1, 1].quiver(xy[:, 0], xy[:, 1], q["u"][:, 0], q["u"][:, 1], color="#222222",
                      angles="xy", pivot="mid", width=0.004)
    return fig


if __name__ == "__main__":
    a = case_parser(__doc__.splitlines()[0]).parse_args()
    geometry = geometry_from_args(a)
    r = run_model(a.mesh, a.zeta, gates_from_args(a, geometry), T_wall=a.T_wall, geometry=geometry)
    m = moments_on_mesh(r)
    print(describe_case(a, len(r["J"])) + f", mesh nodes {len(m['nodes'])}")
    probe = geometry["probe"]
    if probe is not None:
        c = moments(probe[None, :], r)
        u = c["u"][0]
        print(f"probe ({probe[0]:.4g}, {probe[1]:.4g}): n {c['n'][0]:.4e} m^-3, "
              f"u ({u[0]:.1f}, {u[1]:.1f}, {u[2]:.1f}) m/s, T {c['T'][0]:.2f} K, p {c['p'][0]:.4e} Pa")
    fig = plot_moments(r, m)
    if a.save:
        fig.savefig(a.save, dpi=120)
    else:
        plt.show()
