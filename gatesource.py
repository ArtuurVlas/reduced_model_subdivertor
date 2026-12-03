"""Gate source for drifting Maxwellians in the 2D (extruded) box.

Implements derivation.md, "Gate source in 2D for drifting Maxwellians".

A gate component is a dict {"n": density [m^-3], "T": temperature [K],
"V": drift velocity (V_x, V_y, V_z) [m/s]}. n is the density of the full Maxwellian
outside the gate; only its inward half enters. A gate is a list of components.

Directions leaving a gate are given by the in-plane angle alpha [rad] from the gate's
inward unit normal n_g toward its unit tangent t_g:  e = cos(alpha) n_g + sin(alpha) t_g.
"""
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.special import erfc

from constants import K_B, M_D2


def _beta(comp):
    """beta = m / (2 k T) [s^2 m^-2]."""
    return M_D2 / (2 * K_B * comp["T"])


def G_alpha(alpha, comp, normal, tangent):
    """Speed-integrated in-plane distribution G(alpha) [m^-2 s^-1 rad^-1] (item 2).

    G(alpha) = int_0^inf w^2 g(w e) dw for the in-plane Maxwellian g of one component;
    cos(alpha) G(alpha) dalpha is the rate per gate length and depth into dalpha.
    V_z drops out (item 1).
    """
    beta = _beta(comp)
    U = np.asarray(comp["V"], dtype=float)[:2]
    U2 = U @ U
    a = (U @ normal) * np.cos(alpha) + (U @ tangent) * np.sin(alpha)   # a = U . e
    sb = np.sqrt(beta)
    return comp["n"] / np.pi * (
        0.5 * a * np.exp(-beta * U2)
        # exponent -beta (U^2 - a^2) <= 0 since |a| <= |U|: never overflows
        + 0.5 * np.sqrt(np.pi) * sb * (a**2 + 0.5 / beta) * np.exp(-beta * (U2 - a**2)) * erfc(-sb * a)
    )


def inflow_per_length(comp, normal):
    """Inflow per unit gate length and depth, gamma [m^-2 s^-1] (item 3).

    gamma = n [ exp(-beta U_n^2) / (2 sqrt(pi beta)) + (U_n / 2) erfc(-sqrt(beta) U_n) ],
    U_n = in-plane drift along the inward normal. Equals n vbar / 4 for zero drift.
    """
    beta = _beta(comp)
    Un = np.asarray(comp["V"], dtype=float)[:2] @ normal
    return comp["n"] * (np.exp(-beta * Un**2) / (2 * np.sqrt(np.pi * beta))
                        + 0.5 * Un * erfc(-np.sqrt(beta) * Un))


def emission_cdf(components, normal, tangent, n_alpha=4001):
    """Cumulative angular emission law H(alpha) [-] of a gate (item 4).

    Returns (alpha, H): alpha uniform on [-pi/2, pi/2] [rad]; H(alpha) = fraction of the
    gate's inflow leaving at angles below alpha. Sum over components; normalised by the
    analytic total inflow. Zero inflow gives H = 0.
    """
    alpha = np.linspace(-np.pi / 2, np.pi / 2, n_alpha)
    total = sum(inflow_per_length(c, normal) for c in components)
    if total == 0:
        return alpha, np.zeros_like(alpha)
    f = np.cos(alpha) * sum(G_alpha(alpha, c, normal, tangent) for c in components)
    return alpha, cumulative_trapezoid(f, alpha, initial=0.0) / total


def default_gates():
    """Default gate input: each gate one Maxwellian at rest, n = 1e19 m^-3, T = 300 K."""
    rest = lambda: [{"n": 1e19, "T": 300.0, "V": np.zeros(3)}]
    return {"gate1": rest(), "gate2": rest()}
