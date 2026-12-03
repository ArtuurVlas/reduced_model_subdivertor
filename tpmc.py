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
# Only the gate input data and the analytic inflow formula (checked against brute-force
# integration in the tests) are shared; no view factors, H(alpha) or solver.
from gatesource import complete_gates, default_gates, inflow_per_length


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


def _first_hit(pos, d, W, H):
    """Fly from pos (m, 2) along unit directions d (m, 2) to the box boundary [m].

    Only sides the particle moves toward are candidates, so the side it starts on is
    never hit again. Returns the boundary arc coordinate s (m,) [m] of the hit point,
    counter-clockwise from the origin: bottom x, right W + y, top W + H + (W - x),
    left 2W + H + (H - y).
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.stack([np.where(d[:, 1] < 0, -pos[:, 1] / d[:, 1], np.inf),        # bottom
                      np.where(d[:, 0] > 0, (W - pos[:, 0]) / d[:, 0], np.inf),   # right
                      np.where(d[:, 1] > 0, (H - pos[:, 1]) / d[:, 1], np.inf),   # top
                      np.where(d[:, 0] < 0, -pos[:, 0] / d[:, 0], np.inf)])       # left
    side = np.argmin(t, axis=0)
    hit = pos + t[side, np.arange(len(side))][:, None] * d
    x, y = np.clip(hit[:, 0], 0, W), np.clip(hit[:, 1], 0, H)
    return np.choose(side, [x, W + y, W + H + (W - x), 2 * W + H + (H - y)])


def _start_particles(rng, k, panels, gates, gate_rate):
    """Positions (k, 2) [m] and unit directions (k, 2) of particles entering via the gates.

    Gate chosen by its inflow rate, Maxwellian component by its inflow per length,
    position uniform along the gate, velocity from sample_gate_inflow.
    """
    names = list(gates)
    which = rng.choice(len(names), size=k, p=gate_rate / gate_rate.sum())
    pos, d = np.empty((k, 2)), np.empty((k, 2))
    for gi, name in enumerate(names):
        idx = np.where(which == gi)[0]
        if idx.size == 0:                 # e.g. a gate without inflow
            continue
        g = panels["label"] == name
        n_g, t_g = panels["normal"][g][0], panels["tangent"][g][0]
        # gate extent along its tangent
        ends = np.concatenate([panels["p0"][g], panels["p1"][g]])
        a = ends @ t_g
        start, length = ends[np.argmin(a)], a.max() - a.min()
        pos[idx] = start + (rng.random(idx.size) * length)[:, None] * t_g
        comps = gates[name]
        gam = np.array([inflow_per_length(c, n_g) for c in comps])
        ci = rng.choice(len(comps), size=idx.size, p=gam / gam.sum())
        for k_c, c in enumerate(comps):
            j = idx[ci == k_c]
            U = np.asarray(c["V"], dtype=float)
            v_n, v_t, _ = sample_gate_inflow(rng, j.size, c["T"], U[:2] @ n_g, U[:2] @ t_g, U[2])
            d[j] = v_n[:, None] * n_g + v_t[:, None] * t_g
    return pos, d / np.linalg.norm(d, axis=1)[:, None]


def _run_batch(rng, k, panels, gates, gate_rate, zeta_pump, T_wall, max_flights):
    """Track k particles until they are pumped or leave; return per-batch counts."""
    N = len(panels["length"])
    W = max(panels["p0"][:, 0].max(), panels["p1"][:, 0].max())
    H = max(panels["p0"][:, 1].max(), panels["p1"][:, 1].max())
    gate_names = list(gates)
    kind = np.full(N, -1)                         # -1 wall, -2 pump, >= 0 gate index
    kind[panels["label"] == "pump"] = -2
    for gi, name in enumerate(gate_names):
        kind[panels["label"] == name] = gi

    arrivals, emitted = np.zeros(N), np.zeros(N)
    leaving, pumped = np.zeros(len(gate_names)), 0
    pos, d = _start_particles(rng, k, panels, gates, gate_rate)
    for _ in range(max_flights):
        if len(pos) == 0:
            break
        # fly to the boundary and find the panel that is hit
        s = _first_hit(pos, d, W, H)
        i = np.clip(np.searchsorted(panels["s0"], s, side="right") - 1, 0, N - 1)
        arrivals += np.bincount(i, minlength=N)
        # gates: the particle leaves
        gate = kind[i] >= 0
        leaving += np.bincount(kind[i][gate], minlength=len(gate_names))
        # pump: captured with probability zeta
        caught = (kind[i] == -2) & (rng.random(len(i)) < zeta_pump)
        pumped += caught.sum()
        # everything else is re-emitted diffusely from the hit point
        alive = ~gate & ~caught
        i = i[alive]
        p = panels["p0"][i] + ((s[alive] - panels["s0"][i]) / panels["length"][i])[:, None]             * (panels["p1"][i] - panels["p0"][i])
        emitted += np.bincount(i, minlength=N)
        v_n, v_t, _ = sample_diffuse(rng, len(i), T_wall)
        d = v_n[:, None] * panels["normal"][i] + v_t[:, None] * panels["tangent"][i]
        pos, d = p, d / np.linalg.norm(d, axis=1)[:, None]
    else:
        raise RuntimeError(f"{len(pos)} particles still alive after {max_flights} flights")
    return pumped, leaving, arrivals, emitted


def run_tpmc(panels, zeta_pump=0.3, gates=None, n_particles=200_000, n_batches=20,
             seed=12345, max_flights=100_000, T_wall=300.0):
    """Test-particle Monte Carlo of the box; returns a dict of tallies with error bars.

    panels: panel dict (geometry only); zeta_pump [-]; gates: dict label -> list of
    Maxwellian components (default: default_gates()); T_wall [K] (does not affect any
    tally). Rates are per metre depth [s^-1 m^-1], scaled by the total gate inflow.
    Error bars: standard deviation of the n_batches batch means / sqrt(n_batches).
    """
    gates = complete_gates(panels, default_gates() if gates is None else gates)
    rng = np.random.default_rng(seed)
    inflow = {}
    for name, comps in gates.items():
        g = panels["label"] == name
        inflow[name] = panels["length"][g].sum() * sum(inflow_per_length(c, panels["normal"][g][0])
                                                       for c in comps)
    gate_rate = np.array(list(inflow.values()))
    total = gate_rate.sum()
    if total <= 0:
        raise ValueError("the gates have no inflow: nothing to track")

    k = n_particles // n_batches
    batches = [_run_batch(rng, k, panels, gates, gate_rate, zeta_pump, T_wall, max_flights)
               for _ in range(n_batches)]
    pumped = np.array([b[0] for b in batches]) / k
    leaving = np.array([b[1] for b in batches]) / k
    arriving = np.array([b[2] for b in batches]) / k * total
    emitted = np.array([b[3] for b in batches]) / k * total

    mean = lambda a: a.mean(axis=0)
    err = lambda a: a.std(axis=0, ddof=1) / np.sqrt(n_batches)
    names = list(gates)
    return {
        "inflow": inflow,
        "pumped_fraction": mean(pumped), "pumped_fraction_err": err(pumped),
        "leaving_fraction": dict(zip(names, mean(leaving))),
        "leaving_fraction_err": dict(zip(names, err(leaving))),
        "arriving": mean(arriving), "arriving_err": err(arriving),
        "emitted": mean(emitted), "emitted_err": err(emitted),
    }
