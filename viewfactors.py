"""2D view factors between boundary panels of a convex enclosure.

Convention: F[i, j] is the view factor FROM panel i TO panel j [-], i.e. the
fraction of the diffuse (cosine-law) emission of panel i that arrives on panel j.
This is derivation.md's F_ij; its F_ji (j -> i) is F[j, i].
"""
import numpy as np


def _dist(p, q):
    """Pairwise distances |p_i - q_j| [m] for point arrays p (N, 2), q (N, 2) -> (N, N)."""
    d = p[:, None, :] - q[None, :, :]
    return np.hypot(d[..., 0], d[..., 1])


def view_factor_matrix(panels):
    """Crossed-string view factors F (N, N) [-] for counter-clockwise panels.

    The box is convex with no obstructions, so every pair of panels that is not on
    the same straight line sees each other fully (derivation.md, "View factors in the
    2D box"). With a, b the ends of panel i and c, d the ends of panel j, both running
    counter-clockwise, the crossed strings are a-c and b-d, the uncrossed ones b-c, a-d:
        F[i, j] = (|ac| + |bd| - |bc| - |ad|) / (2 L_i)
    """
    a, b = panels["p0"], panels["p1"]
    F = (_dist(a, a) + _dist(b, b) - _dist(b, a) - _dist(a, b)) / (2 * panels["length"][:, None])

    # Panels on the same straight line (incl. i == j) cannot see each other
    t = panels["tangent"]
    cross = lambda q: t[:, None, 0] * (q[None, :, 1] - a[:, None, 1]) \
                    - t[:, None, 1] * (q[None, :, 0] - a[:, None, 0])
    collinear = (np.abs(cross(a)) < 1e-12) & (np.abs(cross(b)) < 1e-12)
    F[collinear] = 0.0
    return F
