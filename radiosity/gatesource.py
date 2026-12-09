"""Gate source for drifting Maxwellians in the 2D (extruded) box.

Implements derivation.md, "Gate source in 2D for drifting Maxwellians".

A gate component is a dict {"n": density [m^-3], "T": temperature [K],
"V": drift velocity (V_x, V_y, V_z) [m/s]}. n is the density of the full Maxwellian
outside the gate; only its inward half enters. A gate is a list of components.

Directions leaving a gate are given by the in-plane angle alpha [rad] from the gate's
inward unit normal n_g toward its unit tangent t_g:  e = cos(alpha) n_g + sin(alpha) t_g.
"""
import math
import numbers

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.special import erfc

from radiosity.constants import K_B, M_D2
from radiosity.visibility import visible_pieces


def _beta(comp):
    """beta = m / (2 k T) [s^2 m^-2]."""
    return M_D2 / (2 * K_B * comp["T"])


def G_alpha(alpha, comp, normal, tangent):
    """Angular particle flux G(alpha) [m^-2 s^-1 rad^-1].

    G(alpha) = int_0^inf w^2 g(w e) dw for the in-plane Maxwellian g of one component;
    cos(alpha) G(alpha) dalpha is the rate per gate length and depth into dalpha.
    V_z drops out .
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
    """Inflow per unit gate length and depth, gamma [m^-2 s^-1].

    gamma = n [ exp(-beta U_n^2) / (2 sqrt(pi beta)) + (U_n / 2) erfc(-sqrt(beta) U_n) ],
    U_n = in-plane drift along the inward normal. Equals n vbar / 4 for zero drift.
    """
    beta = _beta(comp)
    Un = np.asarray(comp["V"], dtype=float)[:2] @ normal
    return comp["n"] * (np.exp(-beta * Un**2) / (2 * np.sqrt(np.pi * beta))
                        + 0.5 * Un * erfc(-np.sqrt(beta) * Un))


def emission_cdf(components, normal, tangent, n_alpha=4001):
    """Cumulative angular emission distribution H(alpha) [-] of a gate (item 4).

    Returns (alpha, H): alpha uniform on [-pi/2, pi/2] [rad]; H(alpha) = fraction of the
    gate's inflow leaving at angles below alpha. Sum over components. H is normalised by
    its own numerical total, so H(pi/2) = 1 exactly: the adapted view factors then close
    exactly and the model conserves the analytic inflow exactly. Zero inflow gives H = 0.
    """
    alpha = np.linspace(-np.pi / 2, np.pi / 2, n_alpha)
    f = np.cos(alpha) * sum(G_alpha(alpha, c, normal, tangent) for c in components)
    cum = cumulative_trapezoid(f, alpha, initial=0.0)
    if cum[-1] == 0:
        return alpha, np.zeros_like(alpha)
    return alpha, cum / cum[-1]


def complete_gates(panels, gates):
    """Gate input for every gate on the panels: dict label -> list of components.

    The set of gates comes from the panel labels ("gate..."), so both models agree on
    which panels are open. A gate missing from `gates` is open but has no inflow (empty
    list). A label in `gates` that is not on the panels raises ValueError.
    """
    labels = sorted({str(l) for l in panels["label"] if str(l).startswith("gate")})
    unknown = sorted(set(gates) - set(labels))
    if unknown:
        raise ValueError(f"gate(s) {unknown} not on the panels; the panels have {labels}")
    return {g: list(gates.get(g, [])) for g in labels}


def _gate_labels(panels):
    return sorted({str(l) for l in panels["label"] if str(l).startswith("gate")})


def complete_absorbance(panels, absorbance, zeta_pump):
    """Absorbance alpha [-] of every gate on the panels: dict label -> float, default 1.

    A gate captures alpha of the gas reaching it (it leaves) and re-emits the rest
    diffusely. Raises ValueError for a label that is not a gate on the panels, a value
    that is not a finite number in [0, 1], or no sink (zeta_pump = 0 and every alpha = 0).
    """
    labels = _gate_labels(panels)
    absorbance = {} if absorbance is None else absorbance
    unknown = sorted(set(absorbance) - set(labels))
    if unknown:
        raise ValueError(f"absorbance: gate(s) {unknown} not on the panels; the panels have {labels}")
    out = {}
    for g in labels:
        a = absorbance.get(g, 1.0)
        if not isinstance(a, numbers.Real) or not (0.0 <= a <= 1.0):
            raise ValueError(f"absorbance[{g!r}] must be a number in [0, 1], got {a!r}")
        out[g] = float(a)
    if zeta_pump == 0 and all(a == 0 for a in out.values()):
        raise ValueError("no sink: zeta_pump = 0 and every gate has absorbance 0, "
                         "so the gas has no way out")
    return out


def gate_temperatures(panels, gates, absorbance, T_reflect=None):
    """Re-emission temperature T_gate [K] per gate: dict label -> float, NaN where alpha = 1.

    gates, absorbance: completed dicts (complete_gates, complete_absorbance). T_gate is
    the inflow-weighted temperature of the gate's components, sum_k gamma_k T_k /
    sum_k gamma_k (gamma_k = inflow_per_length), unless T_reflect[label] is given.
    Raises ValueError for an unknown label or a bad value in T_reflect, and for a gate
    with alpha < 1, no inflow and no T_reflect.
    """
    T_reflect = {} if T_reflect is None else T_reflect
    unknown = sorted(set(T_reflect) - set(absorbance))
    if unknown:
        raise ValueError(f"T_reflect: gate(s) {unknown} not on the panels; "
                         f"the panels have {sorted(absorbance)}")
    out = {}
    for g, a in absorbance.items():
        if g in T_reflect:
            t = T_reflect[g]
            if not isinstance(t, numbers.Real) or not (math.isfinite(t) and t > 0):
                raise ValueError(f"T_reflect[{g!r}] must be a finite temperature > 0 [K], got {t!r}")
            out[g] = float(t)
        elif a == 1.0:
            out[g] = np.nan
        else:
            n_g = panels["normal"][panels["label"] == g][0]
            gam = np.array([inflow_per_length(c, n_g) for c in gates.get(g, [])])
            if gam.sum() == 0:
                raise ValueError(f"{g}: absorbance < 1 needs T_reflect (no inflow to take T from)")
            out[g] = float(gam @ np.array([c["T"] for c in gates[g]]) / gam.sum())
    return out


def default_gates():
    """Default gate input: each gate one Maxwellian at rest, n = 1e19 m^-3, T = 300 K."""
    rest = lambda: [{"n": 1e19, "T": 300.0, "V": np.zeros(3)}]
    return {"gate1": rest(), "gate2": rest()}


def gate_view_factors(panels, gate_label, alpha, H, n_gauss=16):
    """Adapted view factors Ftilde (N,) [-] from a gate to every panel (item 4).

    Ftilde_gi = (1 / L_g) int_g |H(alpha_2(s)) - H(alpha_1(s))| ds, where alpha_1,2(s)
    [rad] are the directions from gate point s to the two ends of the part of panel i
    visible from s (derivation.md, polygon part 4) and (alpha, H) is the gate's emission
    law from emission_cdf. The ds integral is Gauss-Legendre with n_gauss points per
    gate panel. Panels on the gate's line get 0.
    """
    g = np.where(panels["label"] == gate_label)[0]
    n_g, t_g = panels["normal"][g[0]], panels["tangent"][g[0]]

    # Gauss-Legendre points s (M, 2) [m] and weights w (M,) [m] along all gate panels
    x, wq = np.polynomial.legendre.leggauss(n_gauss)
    p0, p1, L = panels["p0"][g], panels["p1"][g], panels["length"][g]
    s = (0.5 * (p0 + p1))[:, None, :] + 0.5 * x[None, :, None] * (p1 - p0)[:, None, :]
    s = s.reshape(-1, 2)
    w = (0.5 * L[:, None] * wq[None, :]).ravel()

    # visible piece [q_a, q_b] of every panel from every gate point, as (M, N) arrays
    pc = visible_pieces(s, panels, normal=n_g)
    M, N = len(s), len(panels["length"])
    first = np.unique(pc["point"] * N + pc["panel"], return_index=True)[1]
    qa = np.full((M, N, 2), np.nan)
    qb = np.full((M, N, 2), np.nan)
    qa[pc["point"][first], pc["panel"][first]] = pc["qa"][first]
    qb[pc["point"][first], pc["panel"][first]] = pc["qb"][first]

    def H_of(d):
        """H of the directions d (..., 2) from gate points."""
        return np.interp(np.arctan2(d @ t_g, d @ n_g), alpha, H)

    window = np.nan_to_num(np.abs(H_of(qb - s[:, None, :]) - H_of(qa - s[:, None, :])))  # 0: not seen
    extra = np.setdiff1d(np.arange(len(pc["point"])), first)  # a second piece of one panel:
    xs = s[pc["point"][extra]]                                # never in a polygon without islands
    np.add.at(window, (pc["point"][extra], pc["panel"][extra]),
              np.abs(H_of(pc["qb"][extra] - xs) - H_of(pc["qa"][extra] - xs)))
    Ftilde = w @ window / L.sum()

    # Panels on the gate's own straight line receive nothing
    on_line = lambda p: np.abs((p - p0[0]) @ n_g) < 1e-12
    Ftilde[on_line(panels["p0"]) & on_line(panels["p1"])] = 0.0
    return Ftilde


def gate_arrival_rates(panels, gates, n_gauss=16, n_alpha=4001):
    """Direct arrival rate from the gates on every panel, and the gate inflows.

    gates: dict gate label -> list of components (see module docstring).
    Returns (Y, Gamma): Y (N,) [s^-1 m^-1], Y_i = sum_g Gamma_g Ftilde_gi;
    Gamma: dict label -> L_g sum_k gamma_k [s^-1 m^-1] (inflow per metre depth).
    """
    Y = np.zeros(len(panels["length"]))
    Gamma = {}
    for label, comps in gates.items():
        g = np.where(panels["label"] == label)[0]
        n_g, t_g = panels["normal"][g[0]], panels["tangent"][g[0]]
        Gamma[label] = panels["length"][g].sum() * sum(inflow_per_length(c, n_g) for c in comps)
        alpha, H = emission_cdf(comps, n_g, t_g, n_alpha)
        Y += Gamma[label] * gate_view_factors(panels, label, alpha, H, n_gauss)
    return Y, Gamma
