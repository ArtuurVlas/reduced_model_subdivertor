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


def inside_polygon(points, panels, tol=1e-12):      #necessary because probes and the 10x10 grid are not always inside the gas, also to determine boundary nodes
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


def first_hit(pos, d, panels, eps=1e-9, skip=None):     # required for deterministic model, for moments and modified viewing factors
    """First panel met by rays from pos (m, 2) [m] along unit directions d (m, 2).

    Returns (i (m,) panel index, t (m,) distance [m]); i = -1, t = inf if none. Only
    t > eps counts, so the panel (or straight line) a ray starts on is never hit.
    skip (m, N) bool: panels each ray ignores.
    """
    a, e = panels["p0"], panels["p1"] - panels["p0"]
    w = a[None] - pos[:, None, :]                           # p0 - pos
    den = _cross(d[:, None, :], e[None])
    with np.errstate(divide="ignore", invalid="ignore"):
        t = _cross(w, e[None]) / den
        u = _cross(w, d[:, None, :]) / den
    ok = (den != 0) & (t > eps) & (u >= -1e-12) & (u <= 1 + 1e-12)
    if skip is not None:
        ok &= ~skip
    t = np.where(ok, t, np.inf)
    i = np.argmin(t, axis=1)
    t_min = t[np.arange(len(i)), i]
    return np.where(np.isfinite(t_min), i, -1), t_min


MAX_RAYS_X_PANELS = 2_000_000     # size of first_hit's (rays, panels) arrays per chunk


def visible_pieces(points, panels, normal=None, chunk=None, strict=True):
    """Visible pieces of every panel from every point.

    points (M, 2) [m]. normal None: points strictly inside the gas, all directions.
    normal (2,): points on one straight piece of boundary whose inward normal this is;
    only directions on its gas side, panels on that line are never seen.
    Returns a dict of flat arrays over the pieces: "point" (P,), "panel" (P,), "qa", "qb"
    (P, 2) [m], q_a nearer the panel's p0. A fully visible panel gives exactly p0, p1.
    strict: a ray that meets no panel is an error (point outside the gas); False: that
    direction sees nothing (open sets of panels, as in unit tests of single segments).
    chunk: points per call of first_hit; None keeps rays x panels below MAX_RAYS_X_PANELS
    (each point casts up to 2N + 2 rays). The pieces do not depend on it.
    """
    pts = np.atleast_2d(np.asarray(points, dtype=float))
    if chunk is None:
        N = len(panels["p0"])
        chunk = max(1, MAX_RAYS_X_PANELS // ((2 * N + 2) * N))
    parts = [_pieces(pts[s:s + chunk], s, panels, normal, strict) for s in range(0, len(pts), chunk)]
    if not parts:
        return {"point": np.zeros(0, int), "panel": np.zeros(0, int),
                "qa": np.zeros((0, 2)), "qb": np.zeros((0, 2))}
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def _pieces(x, offset, panels, normal, strict):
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
    skip = None
    if normal is not None:              # panels on the point's own boundary line: never seen
        off = lambda q: np.abs((q[None] - x[:, None, :]) @ np.asarray(normal, float))
        skip = ((off(p0) < 1e-9) & (off(p1) < 1e-9))[b_idx]
    # eps 1e-12 m: points nudged 1e-9 m off the boundary still see the panel next to them
    j, _ = first_hit(x[b_idx], np.column_stack([np.cos(mid), np.sin(mid)]), panels,
                     eps=1e-12, skip=skip)
    # a sliver < 1e-9 rad that meets nothing (a ray grazing along a diagonal gate from a
    # point 1e-16 m off its line) sees nothing worth counting: dropped like j = -1 below
    lost = (j < 0) & (hi - lo >= 1e-9)
    if strict and np.any(lost):
        bad = x[b_idx[lost][0]]
        raise ValueError(f"visible_pieces: a ray from {bad.tolist()} meets no panel "
                         "(point outside the gas, or on the boundary without normal?)")

    # 3. cut the piece out of panel j with the two bounding rays (as positions u on j);
    #    rays that meet nothing (slivers, or strict=False) keep j = -1, dropped in step 4
    jj = np.maximum(j, 0)
    w = p0[jj] - x[b_idx]

    def u_of(angle):
        r = np.column_stack([np.cos(angle), np.sin(angle)])
        with np.errstate(divide="ignore", invalid="ignore"):
            u = _cross(w, r) / _cross(r, e[jj])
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
    keep = (u_max > u_min) & (pj >= 0)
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


def reflex_corners(panels, tol=1e-12):
    """Inward corners (R, 2) [m]: junctions p1 of panel k = p0 of panel k + 1 where the
    counter-clockwise boundary turns right (interior angle > 180 degrees)."""
    p0, p1, t = panels["p0"], panels["p1"], panels["tangent"]
    nxt = np.roll(np.arange(len(p0)), -1)
    joined = np.all(p1 == p0[nxt], axis=1)
    right = _cross(t, t[nxt]) < -tol
    return p1[joined & right]


def _sees(P, Q, panels, tol=1e-12):
    """(len P, len Q) bool: the segment from P[i] to Q[j] stays in the gas (touching the
    wall or running along it allowed). P, Q points inside or on the boundary."""
    a, b = panels["p0"], panels["p1"]
    out = np.zeros((len(P), len(Q)), bool)
    for s in range(0, len(P), 16):
        p = P[s:s + 16, None, None, :]                       # (B, 1, 1, 2)
        q = Q[None, :, None, :]                              # (1, Mq, 1, 2)
        pq = q - p
        scale = np.linalg.norm(pq, axis=-1) * np.linalg.norm(b - a, axis=-1)
        o = lambda u, v, w: np.where(np.abs(_cross(v - u, w - u)) <= tol * scale, 0.0,
                                     _cross(v - u, w - u))
        proper = (o(p, q, a) * o(p, q, b) < 0) & (o(a, b, p) * o(a, b, q) < 0)
        ok = ~np.any(proper, axis=-1)                         # (B, Mq)

        # the segment may still leave the gas through a corner it passes exactly:
        # test the middle of every part between the corners on it
        L2 = np.sum(pq * pq, axis=-1)
        with np.errstate(divide="ignore", invalid="ignore"):
            lam = np.sum((a - p) * pq, axis=-1) / L2         # position of each corner on pq
        off = np.abs(_cross(pq, a - p)) <= tol * np.sqrt(L2) * (1 + np.linalg.norm(a, axis=-1))
        on = off & (lam > 1e-12) & (lam < 1 - 1e-12)
        mids = 0.5 * np.ones(ok.shape)
        test_pts = [(np.nonzero(ok), mids[ok])]
        if np.any(on & ok[..., None]):
            ib, iq, ic = np.nonzero(on & ok[..., None])
            pair = ib * len(Q) + iq
            order = np.lexsort((lam[ib, iq, ic], pair))
            pair, l = pair[order], lam[ib, iq, ic][order]
            first = np.r_[True, pair[1:] != pair[:-1]]
            prev = np.where(first, 0.0, np.r_[0.0, l[:-1]])
            last = np.r_[pair[1:] != pair[:-1], True]
            m = np.r_[0.5 * (prev + l), 0.5 * (l[last] + 1.0)]
            pr = np.r_[pair, pair[last]]
            test_pts.append(((pr // len(Q), pr % len(Q)), m))
        for (ib, iq), m in test_pts:
            x = P[s + ib] + m[:, None] * (Q[iq] - P[s + ib])
            inside, on_b = inside_polygon(x, panels)
            bad = ~(inside | on_b)
            ok[ib[bad], iq[bad]] = False
        out[s:s + 16] = ok
    return out


def _minplus(A, B):
    """(A min-plus B)[i, j] = min_k A[i, k] + B[k, j]."""
    return np.min(A[:, :, None] + B[None, :, :], axis=1)


def taut_distances(p, q, panels):
    """(len p, len q) [m]: length of the shortest path inside the gas from p[i] to q[j]. 
    Points inside or on the boundary. Without inward corners this is exactly the straight distance."""
    p, q = np.atleast_2d(np.asarray(p, float)), np.atleast_2d(np.asarray(q, float))
    d = p[:, None, :] - q[None, :, :]
    D = np.hypot(d[..., 0], d[..., 1])
    R = reflex_corners(panels)
    if len(R) == 0:
        return D
    dist = lambda u, v: np.hypot(*(u[:, None, :] - v[None, :, :]).transpose(2, 0, 1))
    DR = np.where(_sees(R, R, panels), dist(R, R), np.inf)
    for k in range(len(R)):                                  # Floyd-Warshall to find shortest path
        DR = np.minimum(DR, DR[:, k:k + 1] + DR[k:k + 1, :])
    to_R = np.where(_sees(p, R, panels), dist(p, R), np.inf)
    from_R = np.where(_sees(R, q, panels), dist(R, q), np.inf)
    around = _minplus(_minplus(to_R, DR), from_R)
    return np.where(_sees(p, q, panels), D, around)
