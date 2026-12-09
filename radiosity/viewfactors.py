"""2D view factors between the boundary panels of a polygon (crossed strings, taut).

Convention: F[i, j] is the view factor FROM panel i TO panel j [-], i.e. the
fraction of the diffuse (cosine-law) emission of panel i that arrives on panel j.
This is derivation.md's F_ij; its F_ji (j -> i) is F[j, i].
"""
import numpy as np

from radiosity.visibility import taut_distances


def view_factor_matrix(panels):
    """Crossed-string view factors F (N, N) [-] for counter-clockwise panels.

    With a, b the ends of panel i and c, d the ends of panel j, both running
    counter-clockwise, the crossed strings are a-c and b-d, the uncrossed ones b-c, a-d:
        F[i, j] = (g(a, c) + g(b, d) - g(b, c) - g(a, d)) / (2 L_i)
    g = length of the string pulled tight inside the gas (derivation.md, "Arbitrary
    polygon geometry", part 3); in a convex shape g is the straight distance.
    """
    a, b = panels["p0"], panels["p1"]
    ends, k = np.unique(np.concatenate([a, b]), axis=0, return_inverse=True)
    G = taut_distances(ends, ends, panels)          # once for all end points
    ia, ib = k.ravel()[:len(a)], k.ravel()[len(a):]
    g = lambda i, j: G[np.ix_(i, j)]
    F = (g(ia, ia) + g(ib, ib) - g(ib, ia) - g(ia, ib)) / (2 * panels["length"][:, None])

    # Panels on the same straight line (incl. i == j) cannot see each other
    t = panels["tangent"]
    cross = lambda q: t[:, None, 0] * (q[None, :, 1] - a[:, None, 1]) \
                    - t[:, None, 1] * (q[None, :, 0] - a[:, None, 0])
    collinear = (np.abs(cross(a)) < 1e-12) & (np.abs(cross(b)) < 1e-12)
    F[collinear] = 0.0
    return F
