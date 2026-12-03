"""Test-particle Monte Carlo (TPMC) for the 2D box: an independent check of the
deterministic radiosity model. It uses its own velocity sampling and ray tracing,
and shares only the panel geometry (for tallying hits) with the deterministic model.

Velocities are sampled in the local frame of the emitting surface:
v_n along the inward normal, v_t along the panel tangent (both in the plane) and v_z
out of plane [m/s]. In the extruded box only (v_n, v_t) set the 2D flight direction.
"""
from math import erf, pi, sqrt

import numpy as np

from constants import K_B, M_D2


def _beta(T):
    """beta = m / (2 k T) [s^2 m^-2] for D2 at temperature T [K]."""
    return M_D2 / (2 * K_B * T)


def sample_diffuse(rng, k, T):
    """k velocities (v_n, v_t, v_z) [m/s] re-emitted diffusely by a wall at T [K].

    Diffuse emission with full accommodation is the flux-weighted half-Maxwellian
    (derivation.md Step 2): f ∝ v_n exp(-beta v^2) for v_n > 0. Its three components are
    independent: v_n has density ∝ v_n exp(-beta v_n^2) (inverse CDF: sqrt(-ln u / beta)),
    v_t and v_z are Normal(0, 1/(2 beta)). This gives the 3D cosine law with the
    flux-weighted speed. Projected onto the plane, the direction alpha = atan2(v_t, v_n)
    has density cos(alpha)/2 on (-pi/2, pi/2), i.e. sin(alpha) is uniform on [-1, 1]:
    the in-plane cosine law that the 2D view factors assume.
    """
    beta = _beta(T)
    sig = np.sqrt(0.5 / beta)
    v_n = np.sqrt(-np.log1p(-rng.random(k)) / beta)        # 1 - u in (0, 1]: no log(0)
    return v_n, rng.normal(0.0, sig, k), rng.normal(0.0, sig, k)


def _flux_normal_component(rng, k, s):
    """k samples x > 0 [-] from p(x) ∝ x exp(-(x - s)^2), by exact rejection sampling.

    x = sqrt(beta) v_n is the normal speed of particles crossing a surface from a
    Maxwellian drifting with normal speed ratio s = sqrt(beta) U_n. With y = x - s the
    target is ∝ (y + s) exp(-y^2) on y > -s.
      s <= 0: propose y ∝ y exp(-y^2) on y > |s| (inverse CDF y = sqrt(s^2 - ln u)),
              accept with probability (y - |s|) / y.
      s >  0: propose y ∝ (|y| + s) exp(-y^2) on y > -s, a mixture of
              |y| exp(-y^2) on (0, inf)   (weight 1/2),
              |y| exp(-y^2) on (-s, 0)    (weight (1 - exp(-s^2)) / 2),
              s exp(-y^2)   on (-s, inf)  (weight s sqrt(pi) (1 + erf(s)) / 2),
              accept with probability (y + s) / (|y| + s).
    """
    out = np.empty(0)
    while out.size < k:
        m = 2 * (k - out.size) + 16
        if s <= 0:
            y = np.sqrt(s * s - np.log1p(-rng.random(m)))
            keep = rng.random(m) * y < y + s                      # (y - |s|) / y
        else:
            w = np.array([0.5, -0.5 * np.expm1(-s * s), 0.5 * s * sqrt(pi) * (1 + erf(s))])
            part = rng.choice(3, size=m, p=w / w.sum())
            y = np.empty(m)
            i = part == 0                                         # |y| e^{-y^2}, y > 0
            y[i] = np.sqrt(-np.log1p(-rng.random(i.sum())))
            i = part == 1                                         # |y| e^{-y^2}, -s < y < 0
            y[i] = -np.sqrt(-np.log1p(rng.random(i.sum()) * np.expm1(-s * s)))
            i = np.where(part == 2)[0]                            # Gaussian, y > -s
            while i.size:
                y[i] = rng.normal(0.0, np.sqrt(0.5), i.size)
                i = i[y[i] <= -s]
            keep = rng.random(m) * (np.abs(y) + s) < y + s
        out = np.concatenate([out, (y + s)[keep]])
    return out[:k]


def sample_gate_inflow(rng, k, T, U_n, U_t, V_z):
    """k velocities (v_n, v_t, v_z) [m/s] of particles entering through a gate.

    The gas outside is a Maxwellian at T [K] drifting with (U_n, U_t, V_z) [m/s] in the
    gate frame (U_n along the inward normal). Crossing particles are flux-weighted:
    v_n > 0 with density ∝ v_n exp(-beta (v_n - U_n)^2) (exact rejection sampling, see
    _flux_normal_component); v_t and v_z are unchanged Maxwellian components,
    Normal(U_t, 1/(2 beta)) and Normal(V_z, 1/(2 beta)).
    """
    beta = _beta(T)
    sig = np.sqrt(0.5 / beta)
    v_n = _flux_normal_component(rng, k, np.sqrt(beta) * U_n) / np.sqrt(beta)
    return v_n, rng.normal(U_t, sig, k), rng.normal(V_z, sig, k)
