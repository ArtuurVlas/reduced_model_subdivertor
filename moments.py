"""Density, flow, temperature and pressure inside the 2D box.

Implements derivation.md, "Moments in 2D" (items 1-7). Every source is a Maxwellian
restricted to the directions leaving the boundary: gate components (drifting) and wall /
pump panels (at rest at T_wall, density n_w = 2 sqrt(pi beta) J). A moment at a point x
is an integral over the in-plane direction of motion e_phi of closed-form speed
integrals.

Units: points [m]; n [m^-3]; particle flux n u [m^-2 s^-1]; momentum flux
M = m <v v> [kg m^-1 s^-2 = Pa].
"""
import numpy as np
from scipy.special import erfc

from constants import K_B, M_D2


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

    points (M, 2) [m]; J (N,) emitted flux per panel [m^-2 s^-1] (gate panels ignored);
    T_wall [K]. Returns (n (M,), nu (M, 3), Mom (M, 3, 3)).
    """
    w = ~_is_gate(panels)
    Jw = np.asarray(J, dtype=float)[w]
    beta = M_D2 / (2 * K_B * T_wall)
    f1, f2 = _angle_range(points, panels["p0"][w], panels["p1"][w])
    theta = f2 - f1                                  # angle each panel subtends at x
    s2 = np.sin(2 * f2) - np.sin(2 * f1)

    n = np.sqrt(beta / np.pi) * (theta @ Jw)
    nu = np.zeros((len(points), 3))
    nu[:, 0] = 0.5 * (np.sin(f2) - np.sin(f1)) @ Jw
    nu[:, 1] = 0.5 * (np.cos(f1) - np.cos(f2)) @ Jw
    c = M_D2 / np.sqrt(np.pi * beta)
    Mom = np.zeros((len(points), 3, 3))
    Mom[:, 0, 0] = c * (theta / 2 + s2 / 4) @ Jw
    Mom[:, 1, 1] = c * (theta / 2 - s2 / 4) @ Jw
    Mom[:, 0, 1] = Mom[:, 1, 0] = c * (np.cos(2 * f1) - np.cos(2 * f2)) / 4 @ Jw
    Mom[:, 2, 2] = 0.5 * c * (theta @ Jw)
    return n, nu, Mom


def gate_moments(points, panels, gates, n_gauss=64):
    """Contribution of the gates (item 4): Gauss-Legendre over the directions under which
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
