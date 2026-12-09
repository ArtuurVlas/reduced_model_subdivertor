"""What sees what inside a polygon of panels (derivation.md, "Arbitrary polygon geometry").

The panels (radiosity.mesh) form a closed counter-clockwise chain, so they are the polygon.
    inside_polygon   which points are inside the gas, which on the boundary
    first_hit        first panel a ray meets (part 5)
    visible_pieces   the part of every panel seen first from a point (part 2)
    cells_inside     grid cells that lie fully in the gas
"""
import numpy as np


def _cross(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def inside_polygon(points, panels, tol=1e-12):
    """(inside, on_boundary), each (M,) bool, for points (M, 2) [m].

    on_boundary: within tol [m] of a panel. inside: strictly inside (even-odd rule)."""
    pts = np.atleast_2d(np.asarray(points, dtype=float))
    a, b = panels["p0"], panels["p1"]
    e = b - a
    w = pts[:, None, :] - a[None]
    u = np.clip(np.sum(w * e, axis=-1) / np.sum(e * e, axis=-1), 0.0, 1.0)
    on = np.any(np.linalg.norm(w - u[..., None] * e, axis=-1) < tol, axis=1)
    px, py = pts[:, None, 0], pts[:, None, 1]
    up = (a[None, :, 1] > py) != (b[None, :, 1] > py)        # edge crosses the line y = py
    with np.errstate(divide="ignore", invalid="ignore"):
        x_cut = a[:, 0] + (py - a[:, 1]) * e[:, 0] / e[:, 1]
    odd = np.count_nonzero(up & (x_cut > px), axis=1) % 2 == 1
    return odd & ~on, on


def first_hit(pos, d, panels, eps=1e-9):
    """First panel met by rays from pos (m, 2) [m] along unit directions d (m, 2).

    Returns (i (m,) panel index, t (m,) distance [m]); i = -1, t = inf if none. Only
    t > eps counts, so the panel (or straight line) a ray starts on is never hit.
    """
    a, e = panels["p0"], panels["p1"] - panels["p0"]
    w = a[None] - pos[:, None, :]                           # p0 - pos
    den = _cross(d[:, None, :], e[None])
    with np.errstate(divide="ignore", invalid="ignore"):
        t = _cross(w, e[None]) / den
        u = _cross(w, d[:, None, :]) / den
    ok = (den != 0) & (t > eps) & (u >= -1e-12) & (u <= 1 + 1e-12)
    t = np.where(ok, t, np.inf)
    i = np.argmin(t, axis=1)
    t_min = t[np.arange(len(i)), i]
    return np.where(np.isfinite(t_min), i, -1), t_min


def visible_pieces(points, panels, normal=None, chunk=64):
    """Visible pieces of every panel from every point (derivation.md part 2).

    points (M, 2) [m]. normal None: points strictly inside the gas, all directions.
    normal (2,): points on one straight piece of boundary whose inward normal this is;
    only directions on its gas side, panels on that line are never seen.
    Returns a dict of flat arrays over the pieces: "point" (P,), "panel" (P,), "qa", "qb"
    (P, 2) [m], q_a nearer the panel's p0. A fully visible panel gives exactly p0, p1.
    """
    pts = np.atleast_2d(np.asarray(points, dtype=float))
    parts = [_pieces(pts[s:s + chunk], s, panels, normal) for s in range(0, len(pts), chunk)]
    if not parts:
        return {"point": np.zeros(0, int), "panel": np.zeros(0, int),
                "qa": np.zeros((0, 2)), "qb": np.zeros((0, 2))}
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def _pieces(x, offset, panels, normal):
    """visible_pieces for one chunk of points x (B, 2); point indices start at offset."""
    p0, p1 = panels["p0"], panels["p1"]
    e = p1 - p0
    ends = np.concatenate([p0, p1])
    B = len(x)
    ref = 0.0 if normal is None else np.arctan2(normal[1], normal[0])

    # 1. critical directions: to every panel end point, relative to ref, sorted
    d = ends[None] - x[:, None, :]
    psi = np.arctan2(d[..., 1], d[..., 0]) - ref
    psi = (psi + np.pi) % (2 * np.pi) - np.pi                 # in [-pi, pi)
    if normal is None:
        psi = np.sort(psi, axis=1)
        lo, hi = psi, np.concatenate([psi[:, 1:], psi[:, :1] + 2 * np.pi], axis=1)
    else:                                                     # half circle on the gas side
        psi = np.sort(np.concatenate([np.clip(psi, -np.pi / 2, np.pi / 2),
                                      np.full((B, 1), -np.pi / 2), np.full((B, 1), np.pi / 2)], axis=1), axis=1)
        lo, hi = psi[:, :-1], psi[:, 1:]

    # 2. one ray in the middle of every interval
    b_idx, k_idx = np.nonzero(hi - lo > 1e-15)
    lo, hi = lo[b_idx, k_idx] + ref, hi[b_idx, k_idx] + ref
    mid = 0.5 * (lo + hi)
    j, _ = first_hit(x[b_idx], np.column_stack([np.cos(mid), np.sin(mid)]), panels)
    if np.any(j < 0):
        bad = x[b_idx[j < 0][0]]
        raise ValueError(f"visible_pieces: a ray from {bad.tolist()} meets no panel "
                         "(point outside the gas, or on the boundary without normal?)")

    # 3. cut the piece out of panel j with the two bounding rays (as positions u on j)
    w = p0[j] - x[b_idx]

    def u_of(angle):
        r = np.column_stack([np.cos(angle), np.sin(angle)])
        with np.errstate(divide="ignore", invalid="ignore"):
            u = _cross(w, r) / _cross(r, e[j])
        u = np.clip(np.nan_to_num(u, nan=0.0), 0.0, 1.0)
        return np.where(u < 1e-9, 0.0, np.where(u > 1 - 1e-9, 1.0, u))

    ua, ub = u_of(lo), u_of(hi)

    # 4. join neighbouring intervals of one panel (around the circle for inside points)
    start = np.r_[True, (b_idx[1:] != b_idx[:-1]) | (j[1:] != j[:-1])]
    run = np.cumsum(start) - 1
    if normal is None:
        first = np.flatnonzero(np.r_[True, b_idx[1:] != b_idx[:-1]])
        last = np.r_[first[1:], len(b_idx)] - 1
        wrap = (j[first] == j[last]) & (run[first] != run[last])
        remap = np.arange(run[-1] + 1)
        remap[run[last[wrap]]] = run[first[wrap]]           # last run joins the first
        run = remap[run]
    ids, inv = np.unique(run, return_inverse=True)
    u_min = np.full(len(ids), np.inf)
    u_max = np.full(len(ids), -np.inf)
    np.minimum.at(u_min, inv, np.minimum(ua, ub))
    np.maximum.at(u_max, inv, np.maximum(ua, ub))
    lead = np.zeros(len(ids), int)
    lead[inv[::-1]] = np.arange(len(inv))[::-1]               # first interval of each run
    pb, pj = b_idx[lead], j[lead]
    keep = u_max > u_min
    pb, pj, u_min, u_max = pb[keep], pj[keep], u_min[keep], u_max[keep]

    pos = lambda u: np.where((u == 1.0)[:, None], p1[pj],
                             np.where((u == 0.0)[:, None], p0[pj], p0[pj] + u[:, None] * e[pj]))
    return {"point": pb + offset, "panel": pj, "qa": pos(u_min), "qb": pos(u_max)}


def cells_inside(panels, x_edges, y_edges, tol=1e-12):
    """(ny * nx,) bool, cell index iy * nx + ix: the cell lies fully in the gas (its four
    corners inside or on the boundary, and no panel passes through its open interior)."""
    nx, ny = len(x_edges) - 1, len(y_edges) - 1
    X, Y = np.meshgrid(x_edges, y_edges)                      # (ny + 1, nx + 1)
    inside, on = inside_polygon(np.column_stack([X.ravel(), Y.ravel()]), panels)
    ok = (inside | on).reshape(ny + 1, nx + 1)
    corners_ok = (ok[:-1, :-1] & ok[:-1, 1:] & ok[1:, :-1] & ok[1:, 1:]).ravel()

    # a panel a + s e (0 <= s <= 1) through the open cell: Liang-Barsky clipping
    x0 = np.repeat(x_edges[None, :-1], ny, axis=0).ravel()[:, None] + tol
    x1 = np.repeat(x_edges[None, 1:], ny, axis=0).ravel()[:, None] - tol
    y0 = np.repeat(y_edges[:-1, None], nx, axis=1).ravel()[:, None] + tol
    y1 = np.repeat(y_edges[1:, None], nx, axis=1).ravel()[:, None] - tol
    a, e = panels["p0"], panels["p1"] - panels["p0"]
    s_lo, s_hi = np.zeros((nx * ny, len(e))), np.ones((nx * ny, len(e)))
    for k, (c0, c1) in enumerate(((x0, x1), (y0, y1))):
        ak, ek = a[None, :, k], e[None, :, k]
        with np.errstate(divide="ignore", invalid="ignore"):
            sa, sb = (c0 - ak) / ek, (c1 - ak) / ek
        flat = ek == 0
        lo_k = np.where(flat, np.where((ak > c0) & (ak < c1), -np.inf, np.inf), np.minimum(sa, sb))
        hi_k = np.where(flat, np.inf, np.maximum(sa, sb))
        s_lo, s_hi = np.maximum(s_lo, lo_k), np.minimum(s_hi, hi_k)
    crossed = np.any(s_hi > s_lo, axis=1)
    return corners_ok & ~crossed
