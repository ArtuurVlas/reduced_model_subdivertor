"""Density, flow, temperature and pressure inside the gas (any polygon geometry).

Implements derivation.md, "Moments in 2D" (items 1-7) and "Arbitrary polygon geometry"
(part 2): each source is seen only over its visible pieces. Every source is a Maxwellian
restricted to the directions leaving the boundary: gate components (drifting) and wall /
pump panels (at rest at their panel's temperature from the run_model result, density
n_w = 2 sqrt(pi beta) J).
A moment at a point x is an integral over the in-plane direction of motion e_phi of
closed-form speed integrals.

Units: points [m]; n [m^-3]; particle flux n u [m^-2 s^-1]; momentum flux
M = m <v v> [kg m^-1 s^-2 = Pa].
"""
import numpy as np
from scipy.special import erfc

from radiosity.constants import K_B, M_D2
from radiosity.mesh import build_mesh
from radiosity.visibility import cells_inside, inside_polygon, visible_pieces


def direction_kernels(e, comp):
    """Moment densities per radian of direction for one Maxwellian component (item 2).

    e: unit in-plane directions of motion (Q, 2); comp: {"n" [m^-3], "T" [K], "V" [m/s]}.
    Returns a dict of (Q,) arrays:
      dens     [m^-3 rad^-1]          A K_1
      flux_par [m^-2 s^-1 rad^-1]     A K_2          (component along e)
      flux_z   [m^-2 s^-1 rad^-1]     A K_1 V_z
      mom_par  [Pa rad^-1]            m A K_3        (e e component)
      mom_zz   [Pa rad^-1]            m A K_1 (V_z^2 + 1/(2 beta))
      mom_parz [Pa rad^-1]            m A K_2 V_z    (e z component)
    """
    beta = M_D2 / (2 * K_B * comp["T"])
    V = np.asarray(comp["V"], dtype=float)
    U, Vz = V[:2], V[2]
    a = e @ U                                          # drift along e
    x = np.sqrt(beta) * a
    # A = n (beta/pi) exp(-beta (U^2 - a^2)); the exponent is never positive
    A = comp["n"] * beta / np.pi * np.exp(-beta * (U @ U - a * a))
    E, C = np.exp(-x * x), erfc(-x)
    K1 = (E + np.sqrt(np.pi) * x * C) / (2 * beta)
    K2 = a * E / (2 * beta) + np.sqrt(np.pi) / (2 * np.sqrt(beta)) * (a * a + 0.5 / beta) * C
    K3 = (a * a + 1 / beta) * E / (2 * beta) \
        + np.sqrt(np.pi) * a / (2 * np.sqrt(beta)) * (a * a + 1.5 / beta) * C
    m = M_D2
    return {"dens": A * K1, "flux_par": A * K2, "flux_z": A * K1 * Vz,
            "mom_par": m * A * K3, "mom_zz": m * A * K1 * (Vz**2 + 0.5 / beta),
            "mom_parz": m * A * K2 * Vz}


def _angle_range(x, qa, qb):
    """Directions of motion [rad] from the ends qa, qb of segments to points x:
    (phi_1, phi_2), phi_1 <= phi_2; x, qa, qb (P, 2) taken pairwise.
    The signed angle between the two directions avoids any branch-cut wrap."""
    d0, d1 = x - qa, x - qb
    phi_a = np.arctan2(d0[..., 1], d0[..., 0])
    delta = np.arctan2(d0[..., 0] * d1[..., 1] - d0[..., 1] * d1[..., 0], np.sum(d0 * d1, axis=-1))
    return np.minimum(phi_a, phi_a + delta), np.maximum(phi_a, phi_a + delta)


def wall_moments(points, panels, J, T_wall, pieces=None):
    """Contribution of all panels that emit (walls, pump, partly absorbing gates; item 3),
    closed form per visible piece.

    points (M, 2) [m] inside the gas; J (N,) emitted flux per panel [m^-2 s^-1];
    T_wall [K]: one value or (N,) per panel (beta_i per panel); panels with J = 0 or NaN T
    (gates that absorb everything) are skipped;
    pieces: visible_pieces(points, panels), computed here (non-strict) when None.
    Returns (n (M,), nu (M, 3), Mom (M, 3, 3)).
    """
    points = np.atleast_2d(np.asarray(points, dtype=float))
    pc = visible_pieces(points, panels, strict=False) if pieces is None else pieces
    J = np.asarray(J, dtype=float)
    T_all = np.broadcast_to(np.asarray(T_wall, dtype=float), J.shape)
    k = ((J != 0) & np.isfinite(T_all))[pc["panel"]]
    pm, pi = pc["point"][k], pc["panel"][k]
    Jw, T = J[pi], T_all[pi]
    beta = M_D2 / (2 * K_B * T)
    f1, f2 = _angle_range(points[pm], pc["qa"][k], pc["qb"][k])
    theta = f2 - f1                                  # angle each piece subtends at x
    s2 = np.sin(2 * f2) - np.sin(2 * f1)
    c = M_D2 / np.sqrt(np.pi * beta)
    M_pts = len(points)
    add = lambda v: np.bincount(pm, weights=v * Jw, minlength=M_pts)

    n = add(np.sqrt(beta / np.pi) * theta)
    nu = np.zeros((M_pts, 3))
    nu[:, 0] = add(0.5 * (np.sin(f2) - np.sin(f1)))
    nu[:, 1] = add(0.5 * (np.cos(f1) - np.cos(f2)))
    Mom = np.zeros((M_pts, 3, 3))
    Mom[:, 0, 0] = add(c * (theta / 2 + s2 / 4))
    Mom[:, 1, 1] = add(c * (theta / 2 - s2 / 4))
    Mom[:, 0, 1] = Mom[:, 1, 0] = add(c * (np.cos(2 * f1) - np.cos(2 * f2)) / 4)
    Mom[:, 2, 2] = add(0.5 * c * theta)
    return n, nu, Mom


def _gate_runs(panels, label, pc):
    """Visible runs of one gate from each point: touching pieces of its panels joined.
    Returns (point index (R,), run ends a, b (R, 2) [m]); a fully visible gate gives its
    two end points."""
    k = panels["label"][pc["panel"]] == label
    pm, qa, qb = pc["point"][k], pc["qa"][k], pc["qb"][k]
    t = panels["tangent"][panels["label"] == label][0]
    sa, sb = qa @ t, qb @ t
    lo = np.where((sa <= sb)[:, None], qa, qb)
    hi = np.where((sa <= sb)[:, None], qb, qa)
    s_lo, s_hi = np.minimum(sa, sb), np.maximum(sa, sb)
    o = np.lexsort((s_lo, pm))
    pm, lo, hi, s_lo, s_hi = pm[o], lo[o], hi[o], s_lo[o], s_hi[o]
    start = np.ones(len(pm), bool)                   # a new run: new point, or a gap
    start[1:] = (pm[1:] != pm[:-1]) | (s_lo[1:] > s_hi[:-1] + 1e-12)
    end = np.append(start[1:], True)[:len(pm)]
    return pm[start], lo[start], hi[end]


def gate_moments(points, panels, gates, n_gauss=64, pieces=None):
    """Contribution of the gates: Gauss-Legendre over the directions under which each
    visible run of a gate is seen from each point, summed over its Maxwellian components.

    points (M, 2) [m] inside the gas; gates: dict label -> list of components;
    pieces: visible_pieces(points, panels), computed here (non-strict) when None.
    Returns (n, nu, Mom).
    """
    points = np.atleast_2d(np.asarray(points, dtype=float))
    pc = visible_pieces(points, panels, strict=False) if pieces is None else pieces
    M_pts = len(points)
    n, nu, Mom = np.zeros(M_pts), np.zeros((M_pts, 3)), np.zeros((M_pts, 3, 3))
    xq, wq = np.polynomial.legendre.leggauss(n_gauss)
    for label, comps in gates.items():
        if not comps:
            continue
        rp, a, b = _gate_runs(panels, label, pc)
        f1, f2 = _angle_range(points[rp], a, b)
        phi = 0.5 * (f1 + f2)[:, None] + 0.5 * (f2 - f1)[:, None] * xq[None, :]   # (R, Q)
        w = 0.5 * (f2 - f1)[:, None] * wq[None, :]
        e = np.stack([np.cos(phi), np.sin(phi)], axis=-1)              # (R, Q, 2)
        add = lambda out, v: np.add.at(out, rp, v)
        for c in comps:
            k = {key: v.reshape(phi.shape) for key, v in direction_kernels(e.reshape(-1, 2), c).items()}
            add(n, np.sum(w * k["dens"], axis=1))
            add(nu[:, :2], np.einsum("rq,rqi->ri", w * k["flux_par"], e))
            add(nu[:, 2], np.sum(w * k["flux_z"], axis=1))
            add(Mom[:, :2, :2], np.einsum("rq,rqi,rqj->rij", w * k["mom_par"], e, e))
            add(Mom[:, 2, 2], np.sum(w * k["mom_zz"], axis=1))
            parz = np.einsum("rq,rqi->ri", w * k["mom_parz"], e)
            add(Mom[:, :2, 2], parz)
            add(Mom[:, 2, :2], parz)
    return n, nu, Mom


MAX_PIECES = 2_000_000             # points x panels held at once in _sums (memory)


def _sums(points, result, n_gauss):
    """n, n u and M at points: wall/pump panels (at result["T_panel"]) plus gates,
    over the visible pieces (computed once for both). Points are taken in chunks of at
    most MAX_PIECES / N; each point's sums do not depend on the chunk."""
    p = result["panels"]
    step = max(1, MAX_PIECES // len(p["p0"]))
    parts = []
    for a in range(0, max(len(points), 1), step):
        x = points[a:a + step]
        pc = visible_pieces(x, p)
        wn, wnu, wM = wall_moments(x, p, result["J"], result["T_panel"], pc)
        gn, gnu, gM = gate_moments(x, p, result["gates"], n_gauss, pc)
        parts.append((wn + gn, wnu + gnu, wM + gM))
    return tuple(np.concatenate(k) for k in zip(*parts))


def _derive(n, nu, Mom):
    """u, P, T, p from n, n u and M (item 5). Where n = 0, u, T are NaN and p = 0."""
    with np.errstate(divide="ignore", invalid="ignore"):
        u = nu / n[:, None]
        P = Mom - M_D2 * n[:, None, None] * u[:, :, None] * u[:, None, :]
        T = np.trace(P, axis1=1, axis2=2) / (3 * n * K_B)
    return {"n": n, "nu": nu, "u": u, "M": Mom, "P": P, "T": T, "p": n * K_B * T}


def _inside(points, panels, tol=1e-12, nudge=1e-9):
    """Points (M, 2) [m] ready for evaluation. Points on the boundary (within tol [m])
    are moved nudge [m] along the inward normal of their panel (at a corner: the
    normalised sum of the two normals): the boundary value is the limit from inside
    (item 7); exactly on a panel line the direction range is ambiguous.
    Raises ValueError for points outside the gas."""
    pts = np.array(points, dtype=float)
    inside, on = inside_polygon(pts, panels, tol)
    if np.any(~inside & ~on):
        raise ValueError(f"points outside the gas: {pts[~inside & ~on][:5].tolist()}")
    if on.any():
        x, p0 = pts[on], panels["p0"]
        e = panels["p1"] - p0
        u = np.clip(((x[:, None, :] - p0[None]) * e[None]).sum(-1) / (e * e).sum(-1), 0, 1)
        dist = np.linalg.norm(x[:, None, :] - (p0[None] + u[..., None] * e[None]), axis=-1)
        d = (dist < tol).astype(float) @ panels["normal"]          # sum of the normals
        pts[on] += nudge * d / np.linalg.norm(d, axis=1)[:, None]
    return pts


def moments(points, result, *, n_gauss=64):
    """Moments at points (M, 2) [m] inside the gas (boundary included, as the limit
    from inside) from a run_model result (uses panels, J, gates, T_panel).

    Returns a dict: n [m^-3], nu [m^-2 s^-1] (M, 3), u [m/s] (M, 3), M and P [Pa]
    (M, 3, 3), T [K] (kinetic temperature tr(P)/(3 n k)), p = n k T [Pa].
    """
    pts = _inside(points, result["panels"])
    return _derive(*_sums(pts, result, n_gauss))


def moments_on_mesh(result):
    """Moments at the nodes of the interior triangle mesh (same mesh size as the panels).

    Boundary nodes are evaluated as the limit from inside (see moments). Returns the
    moments dict plus "nodes" (M, 2) and "triangles".
    """
    _, nodes, triangles, _ = build_mesh(result["geometry"], result["mesh_size"])
    out = moments(nodes, result)
    out.update(nodes=nodes, triangles=triangles)
    return out


def cell_average(result, nx=10, ny=10, n_q=4):
    """Moments averaged over the cells of an nx x ny grid over the bounding box.

    n, n u and M are averaged with n_q x n_q Gauss-Legendre points per cell; u, T, p are
    then derived from the averages (the same order as the TPMC cell tallies). Cells not
    fully inside the gas are NaN (no points evaluated there). Cell index
    c = iy * nx + ix. Returns n (C,), nu, u (C, 3), T, p (C,), x_edges, y_edges [m].
    """
    p = result["panels"]
    ends = np.concatenate([p["p0"], p["p1"]])
    x_edges = np.linspace(ends[:, 0].min(), ends[:, 0].max(), nx + 1)
    y_edges = np.linspace(ends[:, 1].min(), ends[:, 1].max(), ny + 1)
    xq, wq = np.polynomial.legendre.leggauss(n_q)
    hx, hy = np.diff(x_edges)[0], np.diff(y_edges)[0]
    # Gauss points of every cell: (C, n_q * n_q, 2), weights summing to 1 per cell
    cx = x_edges[:-1][None, :] + 0.5 * hx * (1 + xq)[:, None]            # (n_q, nx)
    cy = y_edges[:-1][None, :] + 0.5 * hy * (1 + xq)[:, None]            # (n_q, ny)
    X = cx.T[None, :, :, None] * np.ones((ny, 1, 1, n_q))                 # (ny, nx, qx, qy)
    Y = cy.T[:, None, None, :] * np.ones((1, nx, n_q, 1))
    Q = n_q * n_q
    full = cells_inside(p, x_edges, y_edges)
    pts = np.stack([X, Y], axis=-1).reshape(nx * ny, Q, 2)[full].reshape(-1, 2)
    w = (np.outer(wq, wq) / 4).ravel()
    n, nu, Mom = _sums(pts, result, 64)

    def avg(a):                                     # NaN in the cells left out
        out = np.full((nx * ny, *a.shape[1:]), np.nan)
        out[full] = np.einsum("cq...,q->c...", a.reshape(-1, Q, *a.shape[1:]), w)
        return out

    out = _derive(avg(n), avg(nu), avg(Mom))
    out.update(x_edges=x_edges, y_edges=y_edges)
    return out
