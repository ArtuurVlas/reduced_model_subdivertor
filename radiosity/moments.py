"""Density, flow, temperature and pressure inside the 2D box.

Implements derivation.md, "Moments in 2D" (items 1-7). Every source is a Maxwellian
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
from radiosity.mesh import build_box_mesh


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


def _angle_range(points, p0, p1):
    """Directions of motion [rad] from the ends of segments to points: (phi_1, phi_2),
    phi_1 <= phi_2, each (M, N) for points (M, 2) and segments p0, p1 (N, 2).
    The signed angle between the two directions avoids any branch-cut wrap."""
    d0 = points[:, None, :] - p0[None, :, :]
    d1 = points[:, None, :] - p1[None, :, :]
    phi_a = np.arctan2(d0[..., 1], d0[..., 0])
    delta = np.arctan2(d0[..., 0] * d1[..., 1] - d0[..., 1] * d1[..., 0], np.sum(d0 * d1, axis=-1))
    return np.minimum(phi_a, phi_a + delta), np.maximum(phi_a, phi_a + delta)


def _is_gate(panels):
    return np.char.startswith(panels["label"].astype(str), "gate")


def wall_moments(points, panels, J, T_wall):
    """Contribution of all wall and pump panels (item 3), closed form per panel.

    points (M, 2) [m]; J (N,) emitted flux per panel [m^-2 s^-1]; T_wall [K]: one value
    or (N,) per panel (beta_i per panel; gate panels ignored).
    Returns (n (M,), nu (M, 3), Mom (M, 3, 3)).
    """
    w = ~_is_gate(panels)
    Jw = np.asarray(J, dtype=float)[w]
    T = np.broadcast_to(np.asarray(T_wall, dtype=float), w.shape)[w]
    beta = M_D2 / (2 * K_B * T)
    f1, f2 = _angle_range(points, panels["p0"][w], panels["p1"][w])
    theta = f2 - f1                                  # angle each panel subtends at x
    s2 = np.sin(2 * f2) - np.sin(2 * f1)

    n = (np.sqrt(beta / np.pi) * theta) @ Jw
    nu = np.zeros((len(points), 3))
    nu[:, 0] = 0.5 * (np.sin(f2) - np.sin(f1)) @ Jw
    nu[:, 1] = 0.5 * (np.cos(f1) - np.cos(f2)) @ Jw
    c = M_D2 / np.sqrt(np.pi * beta)
    Mom = np.zeros((len(points), 3, 3))
    Mom[:, 0, 0] = (c * (theta / 2 + s2 / 4)) @ Jw
    Mom[:, 1, 1] = (c * (theta / 2 - s2 / 4)) @ Jw
    Mom[:, 0, 1] = Mom[:, 1, 0] = (c * (np.cos(2 * f1) - np.cos(2 * f2)) / 4) @ Jw
    Mom[:, 2, 2] = (0.5 * c * theta) @ Jw
    return n, nu, Mom


def gate_moments(points, panels, gates, n_gauss=64):
    """Contribution of the gates: Gauss-Legendre over the directions under which
    each gate is seen from each point, summed over its Maxwellian components.

    points (M, 2) [m]; gates: dict label -> list of components. Returns (n, nu, Mom).
    """
    M_pts = len(points)
    n, nu, Mom = np.zeros(M_pts), np.zeros((M_pts, 3)), np.zeros((M_pts, 3, 3))
    xq, wq = np.polynomial.legendre.leggauss(n_gauss)
    for label, comps in gates.items():
        if not comps:
            continue
        g = panels["label"] == label
        ends = np.concatenate([panels["p0"][g], panels["p1"][g]])
        s = ends @ panels["tangent"][g][0]
        f1, f2 = _angle_range(points, ends[[np.argmin(s)]], ends[[np.argmax(s)]])
        phi = 0.5 * (f1 + f2) + 0.5 * (f2 - f1) * xq[None, :]          # (M, Q)
        w = 0.5 * (f2 - f1) * wq[None, :]
        e = np.stack([np.cos(phi), np.sin(phi)], axis=-1)              # (M, Q, 2)
        for c in comps:
            k = {key: v.reshape(phi.shape) for key, v in direction_kernels(e.reshape(-1, 2), c).items()}
            n += np.sum(w * k["dens"], axis=1)
            nu[:, :2] += np.einsum("mq,mqi->mi", w * k["flux_par"], e)
            nu[:, 2] += np.sum(w * k["flux_z"], axis=1)
            Mom[:, :2, :2] += np.einsum("mq,mqi,mqj->mij", w * k["mom_par"], e, e)
            Mom[:, 2, 2] += np.sum(w * k["mom_zz"], axis=1)
            parz = np.einsum("mq,mqi->mi", w * k["mom_parz"], e)
            Mom[:, :2, 2] += parz
            Mom[:, 2, :2] += parz
    return n, nu, Mom


def _sums(points, result, n_gauss):
    """n, n u and M at points: wall/pump panels (at result["T_panel"]) plus gates."""
    wn, wnu, wM = wall_moments(points, result["panels"], result["J"], result["T_panel"])
    gn, gnu, gM = gate_moments(points, result["panels"], result["gates"], n_gauss)
    return wn + gn, wnu + gnu, wM + gM


def _derive(n, nu, Mom):
    """u, P, T, p from n, n u and M (item 5). Where n = 0, u, T are NaN and p = 0."""
    with np.errstate(divide="ignore", invalid="ignore"):
        u = nu / n[:, None]
        P = Mom - M_D2 * n[:, None, None] * u[:, :, None] * u[:, None, :]
        T = np.trace(P, axis1=1, axis2=2) / (3 * n * K_B)
    return {"n": n, "nu": nu, "u": u, "M": Mom, "P": P, "T": T, "p": n * K_B * T}


def _inside(points, panels, tol=1e-12, nudge=1e-9):
    """Points (M, 2) [m] ready for evaluation. Points on the box sides (within tol [m])
    are moved nudge [m] toward the box centre: the boundary value is the limit from
    inside (item 7); exactly on a panel line the direction range is ambiguous.
    Raises ValueError for points outside the box."""
    ends = np.concatenate([panels["p0"], panels["p1"]])
    lo, hi = ends.min(axis=0), ends.max(axis=0)
    pts = np.array(points, dtype=float)
    out = np.any((pts < lo - tol) | (pts > hi + tol), axis=1)
    if out.any():
        raise ValueError(f"points outside the box: {pts[out][:5].tolist()}")
    on = np.any((pts < lo + tol) | (pts > hi - tol), axis=1)
    d = 0.5 * (lo + hi) - pts[on]
    pts[on] += nudge * d / np.linalg.norm(d, axis=1)[:, None]
    return pts


def moments(points, result, *, n_gauss=64):
    """Moments at points (M, 2) [m] inside the box (boundary included, as the limit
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
    _, nodes, triangles, _ = build_box_mesh(result["mesh_size"])
    out = moments(nodes, result)
    out.update(nodes=nodes, triangles=triangles)
    return out


def cell_average(result, nx=10, ny=10, n_q=4):
    """Moments averaged over the cells of an nx x ny square grid over the box.

    n, n u and M are averaged with n_q x n_q Gauss-Legendre points per cell; u, T, p are
    then derived from the averages (the same order as the TPMC cell tallies). Cell index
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
    pts = np.stack([X, Y], axis=-1).reshape(-1, 2)
    w = (np.outer(wq, wq) / 4).ravel()
    n, nu, Mom = _sums(pts, result, 64)
    Q = n_q * n_q
    avg = lambda a: np.einsum("cq...,q->c...", a.reshape(nx * ny, Q, *a.shape[1:]), w)
    out = _derive(avg(n), avg(nu), avg(Mom))
    out.update(x_edges=x_edges, y_edges=y_edges)
    return out
