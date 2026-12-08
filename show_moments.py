"""Run the deterministic model and map the gas state inside the box.

Usage:  python show_moments.py [--mesh 0.01] [--zeta 0.3] [--n 1e19] [--T 300]
                               [--V 600 -600 300] [--T_wall 300] [--save moments.png]
Same options as show_results.py. Prints n, u, T, p at the box centre and draws four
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
from radiosity.walls import mean_wall_temperature
from show_results import case_parser, describe_case, gates_from_args


def draw_box(ax, panels):
    """Box outline; gates drawn as gaps with a label, pump as a thick bottom line."""
    # one continuous line per run of consecutive panels with the same label
    # (panels are ordered counter-clockwise, so runs are contiguous along the boundary)
    lab = panels["label"]
    start = np.flatnonzero(np.r_[True, lab[1:] != lab[:-1]])
    for a, b in zip(start, np.r_[start[1:], len(lab)]):
        if lab[a] in ("wall", "pump"):
            xy = np.vstack([panels["p0"][a:b], panels["p1"][b - 1]])
            ax.plot(xy[:, 0], xy[:, 1], color="#222222", lw=4 if lab[a] == "pump" else 1.5,
                    solid_capstyle="butt", solid_joinstyle="miter")
    for g in ("gate1", "gate2"):
        m = panels["label"] == g
        xm = 0.5 * (panels["p0"][m, 0].min() + panels["p1"][m, 0].max())
        ax.text(xm, 0.51, g.replace("gate", "gate "), ha="center", va="bottom", fontsize=9)
    ax.text(0.25, -0.01, "pump", ha="center", va="top", fontsize=9)
    ax.set_xlim(-0.01, 0.51)
    ax.set_ylim(-0.04, 0.55)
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
        draw_box(ax, r["panels"])
        ax.set_title(title)
    # flow arrows at the centres of an n_arrows x n_arrows grid
    c = (np.arange(n_arrows) + 0.5) / n_arrows * 0.5
    X, Y = np.meshgrid(c, c)
    q = moments(np.column_stack([X.ravel(), Y.ravel()]), r)
    axes[1, 1].quiver(X.ravel(), Y.ravel(), q["u"][:, 0], q["u"][:, 1], color="#222222",
                      angles="xy", pivot="mid", width=0.004)
    return fig


if __name__ == "__main__":
    a = case_parser(__doc__.splitlines()[0]).parse_args()
    r = run_model(a.mesh, a.zeta, gates_from_args(a), T_wall=a.T_wall)
    m = moments_on_mesh(r)
    centre = moments(np.array([[0.25, 0.25]]), r)
    print(describe_case(a, len(r["J"])) + f", mesh nodes {len(m['nodes'])}")
    u = centre["u"][0]
    print(f"box centre: n {centre['n'][0]:.4e} m^-3, u ({u[0]:.1f}, {u[1]:.1f}, {u[2]:.1f}) m/s, "
          f"T {centre['T'][0]:.2f} K, p {centre['p'][0]:.4e} Pa")
    fig = plot_moments(r, m)
    if a.save:
        fig.savefig(a.save, dpi=120)
    else:
        plt.show()
