"""Test-particle Monte Carlo (TPMC) in the 2D gas (any polygon): an independent check of the
deterministic radiosity model. It uses its own velocity sampling and ray tracing,
and shares only the panel geometry (for tallying hits) with the deterministic model.

Velocities are sampled in the local frame of the emitting surface:
v_n along the inward normal, v_t along the panel tangent (both in the plane) and v_z
out of plane [m/s]. In the extruded slab only (v_n, v_t) set the 2D flight direction.
"""
from math import erf, pi, sqrt

import numpy as np

from radiosity.constants import K_B, M_D2
# Only the gate input data, the analytic inflow formula (checked against brute-force
# integration in the tests), the T_wall input per panel and the ray-panel intersection
# first_hit (also used for the gate factors' visible pieces) are shared; no view factors,
# taut strings, H(alpha) or solver.
from radiosity.gatesource import (complete_absorbance, complete_gates, default_gates,
                                  gate_temperatures, inflow_per_length)
from radiosity.visibility import cells_inside, first_hit
from radiosity.walls import panel_temperatures


def _beta(T):
    """beta = m / (2 k T) [s^2 m^-2] for D2 at temperature T [K]."""
    return M_D2 / (2 * K_B * T)


def sample_diffuse(rng, k, T):
    """k velocities (v_n, v_t, v_z) [m/s] re-emitted diffusely by a wall at T [K]
    (one value, or (k,) per particle).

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


def _first_hit(pos, d, panels):
    """Fly from pos (m, 2) along unit directions d (m, 2) to the polygon boundary [m].

    A panel whose line the particle sits on (within 1e-9 m) and which it moves away from
    is never a candidate, so the panel it starts on is not hit again, while a neighbour
    across a corner still is. Returns the boundary arc coordinate s (m,) [m] of the hit
    point, s0[i] + |hit - p0[i]| on the panel i that is hit.
    """
    n = panels["normal"]
    dist = np.einsum("mnk,nk->mn", pos[:, None, :] - panels["p0"][None], n)   # to each line
    skip = (np.abs(dist) < 1e-9) & (d @ n.T >= 0)
    i, t = first_hit(pos, d, panels, eps=0.0, skip=skip)
    if np.any(i < 0):
        raise RuntimeError(f"a flight from {pos[i < 0][0].tolist()} left the polygon")
    hit = pos + t[:, None] * d
    return panels["s0"][i] + np.linalg.norm(hit - panels["p0"][i], axis=1)


def _start_particles(rng, k, panels, gates, gate_rate):
    """Positions (k, 2) [m], in-plane velocities (k, 2) [m/s] and v_z (k,) [m/s] of
    particles entering via the gates.

    Gate chosen by its inflow rate, Maxwellian component by its inflow per length,
    position uniform along the gate, velocity from sample_gate_inflow.
    """
    names = list(gates)
    which = rng.choice(len(names), size=k, p=gate_rate / gate_rate.sum())
    pos, v, vz = np.empty((k, 2)), np.empty((k, 2)), np.empty(k)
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
            v_n, v_t, vz[j] = sample_gate_inflow(rng, j.size, c["T"], U[:2] @ n_g, U[:2] @ t_g, U[2])
            v[j] = v_n[:, None] * n_g + v_t[:, None] * t_g
    return pos, v, vz


def chords(pos, end, x_edges, y_edges):
    """Split straight flights from pos (m, 2) to end (m, 2) [m] at the lines of a grid.

    Returns (flight, cell, length): for every piece of a flight inside one grid cell its
    flight index, cell index iy * nx + ix and length [m]; zero-length pieces dropped.
    """
    d = end - pos
    with np.errstate(divide="ignore", invalid="ignore"):
        lx = (x_edges[None, :] - pos[:, :1]) / d[:, :1]       # crossing fractions of x lines
        ly = (y_edges[None, :] - pos[:, 1:]) / d[:, 1:]
    lam = np.concatenate([np.zeros((len(pos), 1)), lx, ly, np.ones((len(pos), 1))], axis=1)
    lam = np.sort(np.where((lam > 0) & (lam < 1) | (lam == 0), lam, 1.0), axis=1)
    lam[:, 0] = 0.0
    L = np.linalg.norm(d, axis=1)
    piece = np.diff(lam, axis=1) * L[:, None]
    mid = pos[:, None, :] + 0.5 * (lam[:, 1:] + lam[:, :-1])[:, :, None] * d[:, None, :]
    nx, ny = len(x_edges) - 1, len(y_edges) - 1
    ix = np.clip(np.searchsorted(x_edges, mid[..., 0], side="right") - 1, 0, nx - 1)
    iy = np.clip(np.searchsorted(y_edges, mid[..., 1], side="right") - 1, 0, ny - 1)
    keep = piece > 0
    flight = np.broadcast_to(np.arange(len(pos))[:, None], piece.shape)
    return flight[keep], (iy * nx + ix)[keep], piece[keep]


def _run_batch(rng, k, panels, gates, gate_rate, zeta_pump, T_panel, max_flights, grid=None,
               absorb=None):
    """Track k particles until they are pumped or leave; return per-batch counts.
    T_panel (N,) [K]: re-emission temperature of each panel; absorb (G,) [-]: absorbance
    of each gate, in the order of gates (default 1: every gate hit leaves).

    With grid = (x_edges, y_edges) also the per-cell track-length sums over all flights:
    sum tau, sum tau v (C, 3), sum tau v v (C, 3, 3), tau = chord / in-plane speed [s].
    """
    N = len(panels["length"])
    gate_names = list(gates)
    absorb = np.ones(len(gate_names)) if absorb is None else np.asarray(absorb, dtype=float)
    kind = np.full(N, -1)                         # -1 wall, -2 pump, >= 0 gate index
    kind[panels["label"] == "pump"] = -2
    for gi, name in enumerate(gate_names):
        kind[panels["label"] == name] = gi

    arrivals, emitted = np.zeros(N), np.zeros(N)
    leaving, pumped = np.zeros(len(gate_names)), 0
    if grid is not None:
        C = (len(grid[0]) - 1) * (len(grid[1]) - 1)
        s_tau, s_v, s_vv = np.zeros(C), np.zeros((C, 3)), np.zeros((C, 3, 3))
    pos, v, vz = _start_particles(rng, k, panels, gates, gate_rate)
    d = v / np.linalg.norm(v, axis=1)[:, None]
    for _ in range(max_flights):
        if len(pos) == 0:
            break
        # fly to the boundary and find the panel that is hit
        s = _first_hit(pos, d, panels)
        i = np.clip(np.searchsorted(panels["s0"], s, side="right") - 1, 0, N - 1)
        hit = panels["p0"][i] + ((s - panels["s0"][i]) / panels["length"][i])[:, None] \
            * (panels["p1"][i] - panels["p0"][i])
        if grid is not None:          # track-length tallies (time spent in each cell)
            f, c, L = chords(pos, hit, *grid)
            tau = L / np.linalg.norm(v[f], axis=1)
            v3 = np.column_stack([v[f], vz[f]])
            s_tau += np.bincount(c, weights=tau, minlength=C)
            for a in range(3):
                s_v[:, a] += np.bincount(c, weights=tau * v3[:, a], minlength=C)
                for b in range(3):
                    s_vv[:, a, b] += np.bincount(c, weights=tau * v3[:, a] * v3[:, b], minlength=C)
        arrivals += np.bincount(i, minlength=N)
        # pump: captured with probability zeta
        caught = (kind[i] == -2) & (rng.random(len(i)) < zeta_pump)
        pumped += caught.sum()
        # gates: the particle leaves with probability alpha (no draws where alpha = 1)
        gate = kind[i] >= 0
        leave = gate.copy()
        part = gate & (absorb[np.maximum(kind[i], 0)] < 1)
        leave[part] = rng.random(part.sum()) < absorb[kind[i][part]]
        leaving += np.bincount(kind[i][leave], minlength=len(gate_names))
        # everything else is re-emitted diffusely from the hit point
        alive = ~leave & ~caught
        i = i[alive]
        emitted += np.bincount(i, minlength=N)
        v_n, v_t, vz = sample_diffuse(rng, len(i), T_panel[i])
        v = v_n[:, None] * panels["normal"][i] + v_t[:, None] * panels["tangent"][i]
        pos, d = hit[alive], v / np.linalg.norm(v, axis=1)[:, None]
    else:
        raise RuntimeError(f"{len(pos)} particles still alive after {max_flights} flights")
    tallies = None if grid is None else (s_tau, s_v, s_vv)
    return pumped, leaving, arrivals, emitted, tallies


def _cell_moments(tallies, scale, area):
    """n, u, T, p per cell for one batch from track-length sums (derivation.md item 5).

    scale: real particles per second per metre depth per test particle [s^-1 m^-1];
    area: cell area [m^2]. Cells without a visit get n = 0, p = 0, u = T = NaN.
    """
    s_tau, s_v, s_vv = tallies
    n = scale * s_tau / area
    nu = scale * s_v / area
    Mom = M_D2 * scale * s_vv / area
    with np.errstate(divide="ignore", invalid="ignore"):
        u = nu / n[:, None]
        P = Mom - M_D2 * n[:, None, None] * u[:, :, None] * u[:, None, :]
        T = np.trace(P, axis1=1, axis2=2) / (3 * n * K_B)
    return n, u, T, np.where(n > 0, n * K_B * T, 0.0)


def _nan_mean_err(a):
    """Mean over batches (axis 0) and its batch error, ignoring NaN batches; NaN where
    fewer than one (mean) or two (error) batches have a value."""
    ok = ~np.isnan(a)
    cnt = ok.sum(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        mean = np.where(ok, a, 0.0).sum(axis=0) / cnt
        var = np.where(ok, (a - mean) ** 2, 0.0).sum(axis=0) / (cnt - 1)
        err = np.sqrt(var / cnt)
    return np.where(cnt > 0, mean, np.nan), np.where(cnt > 1, err, np.nan)


def run_tpmc(panels, zeta_pump=0.3, gates=None, n_particles=200_000, n_batches=20,
             seed=12345, max_flights=100_000, T_wall=300.0, grid=None, absorbance=None,
             T_reflect=None):
    """Test-particle Monte Carlo in the polygon of the panels; returns a dict of tallies
    with error bars.

    panels: panel dict (geometry only); zeta_pump [-]; gates: dict label -> list of
    Maxwellian components (default: default_gates()); T_wall [K]: wall and pump
    re-emission temperature, one number or a dict segment -> T (radiosity.walls); it
    does not affect the flux tallies. absorbance, T_reflect: dict gate -> alpha [-] and
    -> T [K], as in run_model: a gate hit leaves with probability alpha, else it is
    re-emitted diffusely at T_gate. Rates are per metre depth [s^-1 m^-1], scaled by the
    total gate inflow. Error bars: standard deviation of the n_batches batch means /
    sqrt(n_batches).

    grid = (nx, ny): also return "cells", the gas state per cell of an nx x ny grid over
    the bounding box from track-length estimators: n [m^-3], u [m/s] (C, 3), T [K], p [Pa],
    each with its batch error (key + "_err"), and x_edges, y_edges [m]. Cell c = iy * nx + ix.
    u, T, p are derived per batch, then averaged over the batches that visited the cell.
    Cells not fully inside the gas are NaN (value and error).
    """
    gates = complete_gates(panels, default_gates() if gates is None else gates)
    absorbance = complete_absorbance(panels, absorbance, zeta_pump)
    T_gate = gate_temperatures(panels, gates, absorbance, T_reflect)
    _, T_panel = panel_temperatures(panels, T_wall, T_gate)
    absorb = np.array([absorbance[g] for g in gates])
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
    edges = None
    if grid is not None:
        ends = np.concatenate([panels["p0"], panels["p1"]])
        edges = (np.linspace(ends[:, 0].min(), ends[:, 0].max(), grid[0] + 1),
                 np.linspace(ends[:, 1].min(), ends[:, 1].max(), grid[1] + 1))
    batches = [_run_batch(rng, k, panels, gates, gate_rate, zeta_pump, T_panel, max_flights, edges,
                          absorb)
               for _ in range(n_batches)]
    pumped = np.array([b[0] for b in batches]) / k
    leaving = np.array([b[1] for b in batches]) / k
    arriving = np.array([b[2] for b in batches]) / k * total
    emitted = np.array([b[3] for b in batches]) / k * total

    mean = lambda a: a.mean(axis=0)
    err = lambda a: a.std(axis=0, ddof=1) / np.sqrt(n_batches)
    names = list(gates)
    out = {
        "inflow": inflow, "absorbance": absorbance, "T_gate": T_gate,
        "pumped_fraction": mean(pumped), "pumped_fraction_err": err(pumped),
        "leaving_fraction": dict(zip(names, mean(leaving))),
        "leaving_fraction_err": dict(zip(names, err(leaving))),
        "arriving": mean(arriving), "arriving_err": err(arriving),
        "emitted": mean(emitted), "emitted_err": err(emitted),
    }
    if grid is not None:
        area = np.diff(edges[0])[0] * np.diff(edges[1])[0]
        per = [_cell_moments(b[4], total / k, area) for b in batches]
        cells = {"x_edges": edges[0], "y_edges": edges[1]}
        full = cells_inside(panels, *edges)
        for j, key in enumerate(("n", "u", "T", "p")):
            cells[key], cells[key + "_err"] = _nan_mean_err(np.array([q[j] for q in per]))
            cells[key][~full] = cells[key + "_err"][~full] = np.nan
        out["cells"] = cells
    return out
