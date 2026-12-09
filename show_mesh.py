"""Plot the boundary panels as the model sees them.

Usage:  python show_mesh.py [mesh_size_m] [output.png] [--geometry file.toml]
Example: python show_mesh.py 0.05 --geometry geometries/jt60sa_subdivertor.toml
Each panel is drawn in its label colour, dots mark the panel end points, and
the short arrows are the inward normals. The interior triangle mesh (used for the
density, temperature and pressure maps) is drawn in light grey.
"""
import argparse

import matplotlib.pyplot as plt
import numpy as np

from radiosity.geometry import box_geometry, load_geometry
from radiosity.mesh import build_mesh

# Fixed colour per label (wall neutral, the rest in categorical order); gates with
# other names take the EXTRA colours in turn
COLOURS = {"pump": "#257de0", "gate1": "#f47230", "gate2": "#00b894", "wall": "#8c8c8c"}
EXTRA = ("#a05cd5", "#d6a400", "#e0457b")


def plot_panels(panels, ax):
    """Draw panels on a matplotlib axis (coordinates in m)."""
    arrow = 0.4 * panels["length"].mean()
    others = [g for g in dict.fromkeys(panels["label"]) if g not in COLOURS]
    for name, colour in {**COLOURS, **dict(zip(others, EXTRA * len(others)))}.items():
        m = panels["label"] == name
        if not m.any():
            continue
        p0, p1 = panels["p0"][m], panels["p1"][m]
        segs = np.stack([p0, p1], axis=1)
        for s in segs:
            ax.plot(s[:, 0], s[:, 1], color=colour, lw=2, solid_capstyle="butt")
        ax.plot(p0[:, 0], p0[:, 1], "o", color=colour, ms=4, label=f"{name} ({m.sum()} panels)")
        mid = 0.5 * (p0 + p1)
        n = panels["normal"][m]
        ax.quiver(mid[:, 0], mid[:, 1], n[:, 0] * arrow, n[:, 1] * arrow, color=colour,
                  angles="xy", scale_units="xy", scale=1, width=0.003)
    ax.set_aspect("equal")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.legend(loc="best", frameon=False)
    ax.grid(color="#e6e6e6", lw=0.5)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mesh_size", nargs="?", type=float, default=0.05, help="panel size [m]")
    ap.add_argument("output", nargs="?", help="save the figure to this file instead of showing it")
    ap.add_argument("--geometry", help="geometry file (default: the 0.5 m box)")
    a = ap.parse_args()
    mesh_size = a.mesh_size
    geometry = box_geometry() if a.geometry is None else load_geometry(a.geometry)
    panels, nodes, triangles, _ = build_mesh(geometry, mesh_size)
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.triplot(nodes[:, 0], nodes[:, 1], triangles, color="#d0d0d0", lw=0.6)
    plot_panels(panels, ax)
    ax.set_title(f"mesh size {mesh_size} m: {len(panels['length'])} panels, "
                 f"{len(triangles)} triangles")
    fig.tight_layout()
    if a.output:
        fig.savefig(a.output, dpi=120)
    else:
        plt.show()
