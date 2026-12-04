"""Plot the boundary panels as the model sees them.

Usage:  python show_mesh.py [mesh_size_m] [output.png]
Example: python show_mesh.py 0.05
Each panel is drawn in its label colour, dots mark the panel end points, and
the short arrows are the inward normals. The interior triangle mesh (used for the
density, temperature and pressure maps) is drawn in light grey.
"""
import sys

import matplotlib.pyplot as plt
import numpy as np

from radiosity.mesh import build_box_mesh

# Fixed colour per label (wall neutral, the rest in categorical order)
COLOURS = {"pump": "#257de0", "gate1": "#f47230", "gate2": "#00b894", "wall": "#8c8c8c"}


def plot_panels(panels, ax):
    """Draw panels on a matplotlib axis (coordinates in m)."""
    arrow = 0.4 * panels["length"].mean()
    for name, colour in COLOURS.items():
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
    ax.legend(loc="center", frameon=False)
    ax.grid(color="#e6e6e6", lw=0.5)


if __name__ == "__main__":
    mesh_size = float(sys.argv[1]) if len(sys.argv) > 1 else 0.05
    panels, nodes, triangles, _ = build_box_mesh(mesh_size)
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.triplot(nodes[:, 0], nodes[:, 1], triangles, color="#d0d0d0", lw=0.6)
    plot_panels(panels, ax)
    ax.set_title(f"mesh size {mesh_size} m: {len(panels['length'])} panels, "
                 f"{len(triangles)} triangles")
    fig.tight_layout()
    if len(sys.argv) > 2:
        fig.savefig(sys.argv[2], dpi=120)
    else:
        plt.show()
