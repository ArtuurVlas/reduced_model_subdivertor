"""Run the deterministic model and map the gas state inside the gas.

Usage:  python show_moments.py [--mesh 0.01] [--zeta 0.3] [--n 1e19] [--T 300]
                               [--V 600 -600 300] [--T_wall 300] [--geometry file.toml]
                               [--flow arrows|streamlines|both] [--save moments.png]
Same options as show_results.py. Prints n, u, T, p at the geometry's probe point and draws four
maps on the interior mesh: density n [m^-3], pressure p = n k T [Pa], kinetic
temperature T [K] (colours centred on the mean wall temperature) and flow speed |u|
[m/s] with the in-plane flow (--flow): arrows at the mesh nodes, length ~ |u| (default),
lines of the particle flux n u started at the gates with an equal share of the inflow
each (dense lines: strong flux), or both.
"""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from matplotlib.collections import LineCollection
from matplotlib.patches import Polygon
from matplotlib.tri import LinearTriInterpolator, Triangulation

from radiosity.moments import moments, moments_on_mesh
from radiosity.solver import run_model
from radiosity.visibility import inside_polygon
from radiosity.walls import mean_wall_temperature
from show_results import (bounding_box, case_parser, describe_case, gates_from_args,
                          geometry_from_args, label_positions)


FLOWS = ("arrows", "streamlines", "both")


def tri_area(tri):
    """Total area of a Triangulation [m^2]."""
    p = np.column_stack([tri.x, tri.y])[tri.triangles]
    a, b = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    return 0.5 * np.abs(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]).sum()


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


def gate_inflow(r):
    """Gate panel indices and the net rate entering the gas through each [s^-1 m^-1]:
    n u . normal x length at the panel midpoints."""
    P = r["panels"]
    gate = np.flatnonzero(~np.isin(P["label"], ("wall", "pump")))
    nu = moments(0.5 * (P["p0"][gate] + P["p1"][gate]), r)["nu"][:, :2]
    return gate, (nu * P["normal"][gate]).sum(1) * P["length"][gate]


def gate_seeds(r, n_lines):
    """n_lines start points on the gates, each the centre of an equal share of the inflow;
    returns the points (n_lines, 2) [m] and their panel indices."""
    gate, rate = gate_inflow(r)
    rate = np.clip(rate, 0, None)                    # only where gas enters
    cdf = np.r_[0, np.cumsum(rate)]
    q = (np.arange(n_lines) + 0.5) / n_lines * cdf[-1]
    k = np.searchsorted(cdf, q, side="right") - 1    # cdf[k] <= q < cdf[k + 1]
    f = (q - cdf[k]) / rate[k]
    i = gate[k]
    return r["panels"]["p0"][i] + f[:, None] * (r["panels"]["p1"][i] - r["panels"]["p0"][i]), i


def wall_flux(r, m, tol=1e-9):
    """In-plane n u at the mesh nodes (M, 2) with the walls' zero net flux imposed: the
    wall-normal part removed at nodes on one straight wall (also where it meets a gate or
    the pump) and set to zero at corners between walls (the only vector along both)."""
    P, x = r["panels"], m["nodes"]
    nu = m["nu"][:, :2].copy()
    p0, e = P["p0"], P["p1"] - P["p0"]
    t = np.clip(((x[:, None] - p0) * e).sum(-1) / (e * e).sum(-1), 0, 1)
    touch = np.linalg.norm(x[:, None] - (p0 + t[..., None] * e), axis=-1) < tol
    touch &= (P["label"] == "wall")[None]
    for j in np.flatnonzero(touch.any(1)):
        k = np.flatnonzero(touch[j])
        n = P["normal"][k]
        if np.allclose(n, n[0]):                                   # one straight wall
            nu[j] -= (nu[j] @ n[0]) * n[0]
        else:                                                      # corner between walls
            nu[j] = 0.0
    return nu


def streamlines(r, m, n_lines=20, step=0.25):
    """Lines of the in-plane particle flux n u, started at gate_seeds. n u is divergence-free
    and has no net normal component at the walls, so each line ends on the pump or a gate.
    RK4 along n u / |n u| (linear on the mesh) in steps of step x mesh size, halved near
    the boundary; a line ends when even 1/64 of a step leaves the gas. List of (k, 2) [m]."""
    tri = Triangulation(m["nodes"][:, 0], m["nodes"][:, 1], m["triangles"])
    nu = wall_flux(r, m)
    fx, fy = (LinearTriInterpolator(tri, nu[:, c]) for c in (0, 1))

    def direction(p):
        v = np.column_stack([fx(p[:, 0], p[:, 1]).filled(np.nan), fy(p[:, 0], p[:, 1]).filled(np.nan)])
        with np.errstate(invalid="ignore", divide="ignore"):
            return v / np.linalg.norm(v, axis=1)[:, None]      # NaN outside the gas

    seeds, i = gate_seeds(r, n_lines)
    h0 = step * r["mesh_size"]
    p = seeds + 1e-6 * h0 * r["panels"]["normal"][i]         # just off the boundary
    h = np.full(n_lines, h0)
    lines = [[s] for s in seeds]
    alive = np.ones(n_lines, bool)
    for _ in range(int(4 * r["panels"]["length"].sum() / h0)):
        a = np.flatnonzero(alive)
        if not len(a):
            break
        q, hh = p[a], h[a, None]
        k1 = direction(q)
        k2 = direction(q + 0.5 * hh * k1)
        k3 = direction(q + 0.5 * hh * k2)
        k4 = direction(q + hh * k3)
        new = q + hh / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        ok = np.isfinite(new).all(1)
        for j, x in zip(a[ok], new[ok]):
            lines[j].append(x)
        p[a[ok]] = new[ok]
        h[a[ok]] = np.minimum(2 * h[a[ok]], h0)
        h[a[~ok]] /= 2
        alive[a[~ok]] = h[a[~ok]] >= h0 / 64
    return [np.array(line) for line in lines]


def thin_nodes(x, max_n):
    """Indices of at most max_n of the points x (M, 2), evenly spread: in each cell of a
    square grid the point nearest the cell centre, the cells grown until max_n is met.
    All points when M <= max_n."""
    if len(x) <= max_n:
        return np.arange(len(x))
    lo = x.min(0)
    s = np.sqrt(np.ptp(x, 0).prod() / max_n)
    while True:
        cell = np.floor((x - lo) / s).astype(int)
        d = np.linalg.norm(x - lo - (cell + 0.5) * s, axis=1)
        cid = cell[:, 0] * (cell[:, 1].max() + 1) + cell[:, 1]
        order = np.lexsort((d, cid))                          # by cell, nearest first
        keep = order[np.r_[True, cid[order][1:] != cid[order][:-1]]]
        if len(keep) <= max_n:
            return np.sort(keep)
        s *= 1.1


def plot_moments(r, m, flow="arrows", n_lines=20, max_arrows=500):
    """Four maps from a run_model result r and its moments_on_mesh dict m. flow: the
    in-plane flow on the |u| map as "arrows" (at the interior mesh nodes, at most
    max_arrows, length ~ |u|), "streamlines" (n_lines, see streamlines) or "both"."""
    if flow not in FLOWS:
        raise ValueError(f"flow must be one of {FLOWS}, got {flow!r}")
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
    ax = axes[1, 1]
    if flow in ("arrows", "both"):
        inner = np.flatnonzero(inside_polygon(m["nodes"], r["panels"], 1e-9)[0])
        k = inner[thin_nodes(m["nodes"][inner], max_arrows)]
        k = k[np.isfinite(m["u"][k, :2]).all(1)]
        spacing = np.sqrt(tri_area(tri) / len(k))                 # mean distance between arrows
        q = ax.quiver(m["nodes"][k, 0], m["nodes"][k, 1], m["u"][k, 0], m["u"][k, 1], color="#222222",
                  angles="xy", scale_units="xy", scale=speed[k].max() / (1.5 * spacing),
                  pivot="mid", width=0.0025)
        q.set_clip_path(Polygon(r["panels"]["p0"], transform=ax.transData))   # not past the outline
    if flow in ("streamlines", "both"):
        # lines of n u (same direction as u), one equal share of the inflow each
        lines = streamlines(r, m, n_lines)
        ax.add_collection(LineCollection(lines, colors="#222222", linewidths=0.8))
        for line in lines:
            k = len(line) // 2
            if len(line) > 2:
                ax.annotate("", xy=line[k + 1], xytext=line[k],
                            arrowprops=dict(arrowstyle="-|>", color="#222222", lw=0.8))
    return fig


if __name__ == "__main__":
    parser = case_parser(__doc__.splitlines()[0])
    parser.add_argument("--flow", choices=FLOWS, default="arrows", help="flow on the |u| map")
    a = parser.parse_args()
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
    fig = plot_moments(r, m, flow=a.flow)
    if a.save:
        fig.savefig(a.save, dpi=120)
    else:
        plt.show()
