"""Coupling of the reduced models to EIRENE.

Without collisions between the molecules: hand over at the first wall hit. EIRENE follows the gas to its first hit on a sub-divertor surface (all of them absorbing) and prints the absorbed flux per surface.
Walls re-emit diffusely, so where a molecule goes next does not depend on where it came from: a fixed table gives what is pumped and
what goes back through every gate. The table depends on the geometry, the pump capture and the gate absorbance only.

With collisions: hand over at the gates (second half of this file).
"""
import json
import warnings

import numpy as np
from scipy.optimize import brentq, nnls
from scipy.special import erf

from radiosity.constants import K_B, M_D2

SUBDIVERTOR = [*range(39, 74), *range(75, 82), *range(89, 103), 104, 105]     # EIRENE surfaces, as in compare_eirene.py


def read_surfaces(path, numbers=SUBDIVERTOR):
    """{number: (2, 2) end points [m]} of additional surfaces in eirene_add_surfaces.input.json."""
    out = {}

    def walk(x):
        if isinstance(x, dict):
            if x.get("ILIM") in numbers and "P1" in x:
                out[x["ILIM"]] = np.array([x["P1"][:2], x["P2"][:2]]) / 100
            for v in x.values():
                walk(v)
        elif isinstance(x, list):
            for v in x:
                walk(v)
    with open(path) as f:
        walk(json.load(f))
    return out


def match(panels, surfaces, far=0.003):
    """EIRENE surface number per panel: the one closest to the middle of the panel [m]."""
    mid = (panels["p0"] + panels["p1"]) / 2
    keys = list(surfaces)
    a, b = np.array([surfaces[k][0] for k in keys]), np.array([surfaces[k][1] for k in keys])
    s = np.clip(((mid[:, None] - a) * (b - a)).sum(-1) / ((b - a)**2).sum(-1), 0, 1)
    d = np.linalg.norm(mid[:, None] - (a + s[..., None] * (b - a)), axis=-1)
    if d.min(1).max() > far:
        raise ValueError(f"a panel is {d.min(1).max():.4f} m away from every EIRENE surface")
    return np.array(keys)[d.argmin(1)]


def exit_table(model, number, hits=None):
    """(outlets, {surface: chance per outlet}) from a radiosity.solver.run_model result; number: EIRENE surface per panel (match).
    hits: expected first hits per panel (for instance "Y" of a run_model with inflow through this gate only); only their spread within
    a surface is used. Default: evenly spread. Every column adds up to 1."""
    P, z = model["panels"], model["zeta"]
    outlets = ["pump", *model["gates"]]
    out = np.stack([P["label"] == o for o in outlets]) * z
    T = np.linalg.solve((np.eye(len(z)) - model["F"].T * (1 - z)).T, out.T).T
    w = P["length"] if hits is None else np.maximum(hits, 0) + 1e-9 * np.max(hits) * P["length"] / P["length"].max()     # no hits expected: even
    return outlets, {int(k): (T * w)[:, number == k].sum(1) / w[number == k].sum() for k in np.unique(number)}


def returned(table, hits):
    """Flux per outlet for first hits {surface: flux}."""
    return sum(f * table[k] for k, f in hits.items())


# With collisions: hand over at the gates, collisions/dvm.py solves the sub-divertor.

def _half(s):
    """int_0^inf x^m exp(-(x - s)^2) dx / sqrt(pi) for m = 1, 2, 3."""
    i0 = (1 + erf(s)) / 2
    i1 = np.exp(-s * s) / (2 * np.sqrt(np.pi)) + s * i0
    i2 = s * i1 + i0 / 2
    return i1, i2, s * i2 + i1


def maxwellian_from_flux(flux, normal_speed, energy, normal, along=0.0):
    """Drifting Maxwellian {"n", "T", "V"} with the given flux [1/(m^2 s)], and per crossing molecule the mean speed through the surface
    [m/s], mean energy [J] and mean speed along the surface [m/s] (in the direction of normal turned by +90 degrees). normal (2,): unit vector
    in the direction of the flux. Without along, a drift along the surface counts as temperature."""
    normal, energy = np.asarray(normal, float), energy - 0.5 * M_D2 * along**2
    want = M_D2 * normal_speed**2 / energy
    ratio = lambda s: 2 * (_half(s)[1] / _half(s)[0])**2 / (1 + _half(s)[2] / _half(s)[0])
    lo, hi = -2.0, 20.0
    if not ratio(lo) < want < ratio(hi):
        warnings.warn("no drifting Maxwellian has this mean speed and energy: drift limited, flux and energy kept")
    s = lo if want <= ratio(lo) else hi if want >= ratio(hi) else brentq(lambda s: ratio(s) - want, lo, hi)
    i1, _, i3 = _half(s)
    T = energy / (1 + i3 / i1) / K_B
    v = np.sqrt(2 * K_B * T / M_D2)
    return {"n": flux / (v * i1), "T": T, "V": np.array([*(s * v * normal + along * np.array([-normal[1], normal[0]])), 0.0])}


def crossing_moments(maxwellians, normal):
    """(flux, mean normal speed, mean energy, mean speed along the surface) of a sum of drifting Maxwellians through a surface: what EIRENE would report."""
    tot = np.zeros(4)
    for m in maxwellians:
        V, v = np.asarray(m.get("V", (0, 0, 0)), float), np.sqrt(2 * K_B * m["T"] / M_D2)
        vn = V[:2] @ normal
        i1, i2, i3 = _half(vn / v)
        side = 0.5 * M_D2 * (V @ V - vn**2)
        tot += m["n"] * v * np.array([i1, v * i2, K_B * m["T"] * (i1 + i3) + side * i1, i1 * (V[1] * normal[0] - V[0] * normal[1])])
    return tot[0], *(tot[1:] / tot[0])


def maxwellians_from_spectrum(edges, spectrum, normal, normal_speed=None, along=0.0, T=np.geomspace(200, 20000, 14), energy=None):
    """Sum of Maxwellians for gas whose energy spectrum at the gate is known. edges (N+1,) [J], spectrum (N,): flux [1/(m^2 s)] per energy bin.
    Gas at rest at temperature T crosses with the energy distribution x exp(-x), x = E / kT; the shares per T follow from non-negative least
    squares. energy (N,): measured energy flux [W/m^2] per bin. It is then fitted as well, and flux and energy are kept exactly: the flux per
    bin alone says little about the few hottest molecules, which carry most of the energy. T must reach high enough. Then all parts get the drift that gives the mean speed through (normal_speed) and along the gate [m/s]."""
    spectrum = np.asarray(spectrum, float)
    x = np.asarray(edges)[:, None] / (K_B * T)
    rows, want = [-np.diff((1 + x) * np.exp(-x), axis=0), np.ones((1, len(T)))], np.append(spectrum, spectrum.sum()) / spectrum.sum()
    if energy is None:
        share = nnls(np.concatenate(rows), want)[0]
        keep = share > 1e-3 * share.max()
    else:
        energy = np.asarray(energy, float) / spectrum.sum()
        E = energy.sum()
        if not T.min() < E / (2 * K_B) < T.max():
            raise ValueError("the mean energy is outside the range of T")
        big, hot = 1e4, 2 * K_B * T / E             # flux and energy as (nearly) exact conditions
        share = nnls(np.concatenate([rows[0], -np.diff((1 + x + x * x / 2) * np.exp(-x), axis=0) * hot, big * rows[1], big * hot[None]]),
                     np.concatenate([want[:-1], energy / E, [big, big]]))[0]
        keep = share > 0
    share, T = share[keep] / share[keep].sum(), T[keep]
    normal, side = np.asarray(normal, float), np.array([-normal[1], normal[0]])
    E, scale, u = 2 * K_B * share @ T, 1.0, 0.0
    for _ in range(50):                             # the drift carries energy too: cool all parts until the mean energy is that of the spectrum
        v = np.sqrt(2 * K_B * T * scale / M_D2)
        mean = lambda u: sum(a * w * _half(u / w)[1] / _half(u / w)[0] for a, w in zip(share, v)) - (normal_speed or 0)
        u = 0.0 if normal_speed is None else brentq(mean, -2 * v.min(), 10 * v.max())
        h = [_half(u / w) for w in v]
        thermal = sum(a * K_B * t * scale * (1 + i[2] / i[0]) for a, t, i in zip(share, T, h))
        new = scale * max(E - 0.5 * M_D2 * along**2, 0.05 * E) / thermal
        if abs(new - scale) < 1e-10:
            break
        scale = new
    return [{"n": a * spectrum.sum() / (w * i[0]), "T": t * scale, "V": np.array([*(u * normal + along * side), 0.0])} for a, t, w, i in zip(share, T, v, h)]


def return_sources(result, pieces=1):
    """What comes back through every gate, as sources for EIRENE: gate -> list of pieces along the gate, each with its end points [m],
    flux per metre depth [1/(m s)], T [K] and drift V [m/s] of the Maxwellian with the same flux, energy and speeds through and along the gate."""
    P, out = result["mesh"].panels, {}
    for g, r in result["gates"].items():
        order = np.argsort(((P["p0"][r["panels"]] - P["p0"][r["panels"]][0])**2).sum(1))
        out[g] = []
        for part in np.array_split(order, min(pieces, len(order))):
            k, f = r["panels"][part], r["flux"][part]
            d, L = P["p1"][k[0]] - P["p0"][k[0]], P["length"][k].sum()
            e = np.stack([np.cos(r["angle"]), np.sin(r["angle"])])
            normal = np.array([d[1], -d[0]]) / np.hypot(*d)
            vn = (normal @ e)[:, None] * r["speed"]
            normal *= np.sign((f * vn).sum())
            vt = (np.array([-normal[1], normal[0]]) @ e)[:, None] * r["speed"]
            m = maxwellian_from_flux(f.sum() / L, abs((f * vn).sum()) / f.sum(), (f * r["energy"][part]).sum() / f.sum(), normal, (f * vt).sum() / f.sum())
            out[g].append({"p0": P["p0"][k[0]], "p1": P["p1"][k[-1]], "flux": f.sum(), **m})
    return out
