"""Energy spectrum of the D2 coming down through the gates, from a run made with FLIP=1 (coupling_test_inputs.py), as a sum of Maxwellians for dvm.py.
EIRENE prints one signed spectrum per gate (down positive, up negative). In the closed loop
what goes up is what EIRENE itself sent up after its collisions (own). Its energy is measured: total energy going down minus the energy of the signed
spectrum (440-515 K, not the 300 K of the walls). It is added back as a gas at rest of that temperature: nothing to choose.
Without own (gates with all gas going up): above CUT nothing goes up; below CUT the D2 coming down is what is left of its total flux and energy
(wldnm, ewldm), taken as one Maxwellian. The answer then depends on CUT (pumped 0.314-0.322 for 0.4-1.3 eV): only a rough check."""
import os, re
import numpy as np
EV, CUT = 1.602177e-19, float(os.environ.get("CUT", 0.63))


def read(log, skip):
    """(gates 104 and 105 -> type 1 particles, 2 energy -> values per bin in A or W, mean over the iterations from skip on (negative: the last ones)), bin edges [eV]."""
    got, key, edges = {}, None, {}
    for l in open(log, errors="replace"):
        if "SPECTRUM CALCULATED FOR ADDITIONAL SURFACE" in l:
            gate, key, rows = int(l.split()[-1]), None, []
        elif "TYPE OF SPECTRUM" in l:
            key = (gate, 1 if "PARTICLE FLUX" in l else 2); got.setdefault(key, []).append(rows)
        elif key and re.match(r"\s+\d+\s+[\d.E+-]+\s+([\d.E+-]+|INF)\s+[\d.E+-]+\s*$", l):
            i, a, b, v = l.split(); rows.append(float(v) * (float(b) - float(a) if b != "INF" else 1)); edges[int(i)] = float(a)
        elif "INTEGRAL OF SPECTRUM" in l:        # the last bin (all above the range) is printed per eV of an unknown width: take it from the integral
            if key and rows:
                rows[-1] = float(l.split()[-1]) - sum(rows[:-1])
            key = None
    e = np.array([edges[i] for i in sorted(edges)])
    return {k: np.mean([r for r in v[skip:] if len(r) == len(e)], 0) for k, v in got.items()}, e



def own_temperature(s, gate, down, energy, own):
    """T [K] of what EIRENE sends up itself; gas at rest crosses with 2 kT. s: from read; down, own [1/s]; energy [eV per D2 going down]."""
    return (down * energy - s[gate, 2].sum() / EV) / own / 2 * 11604.518


def inflow(log, skip, down, energy, length, normal, own=None, T=np.geomspace(150, 600000, 24)):
    """down [1/s], energy [eV per D2] per gate -> list of lists of Maxwellians {"n", "T", "V"}, and the share and energy share of the hot part."""
    from collisions.coupling import maxwellians_from_spectrum
    s, e = read(log, skip); first = int(np.searchsorted(e, CUT * .99)); out, info = [], []
    edges = np.concatenate([[0], e[1:], [2 * e[-1]]]) * EV
    share = lambda x: -np.diff((1 + x) * np.exp(-x))        # of the flux of a gas at rest between x = E / kT
    for i, (g, F, E, L, n) in enumerate(zip((104, 105), down, energy, length, normal)):
        if own is not None:
            To = own_temperature(s, g, F, E, own[i])
            f = s[g, 1] / EV + own[i] * share(edges / (To / 11604.518 * EV)); lost = f[f < 0].sum() / F; f = np.maximum(f, 0)
            x = edges / (To / 11604.518 * EV); q = np.maximum(s[g, 2] / EV - own[i] * 2 * To / 11604.518 * np.diff((1 + x + x * x / 2) * np.exp(-x)), 0); q *= F * E / q.sum()
            hot = f[first:].sum() / f.sum(); print("   gate %d: spectrum / counted D2 %.4f, negative bins %.4f" % (g, f.sum() / F, lost))
            out.append(maxwellians_from_spectrum(edges, f / f.sum() * F / L, n, T=T, energy=q * EV / L)); info.append((hot, s[g, 2][first:].sum() / EV / (F * E), (F * E - s[g, 2][first:].sum() / EV) / F / (1 - hot) / 2 * 11604.518)); continue
        hot, hotE = np.maximum(s[g, 1][first:], 0) / EV, max(s[g, 2][first:].sum(), 0) / EV      # 1/s, eV/s
        cold = F - hot.sum(); Tc = (F * E - hotE) / cold / 2 * 11604.518
        assert cold > 0 and Tc > 50, (F, hot.sum(), Tc)
        x = np.append(e[1:first + 1], 0)[:-1]; x = np.concatenate([[0], x]) / Tc * 11604.518                    # one Maxwellian below the cut
        c = share(x); c *= cold / c.sum()
        out.append(maxwellians_from_spectrum(edges, np.concatenate([c, hot]) / L, n, T=T)); info.append((hot.sum() / F, hotE / (F * E), Tc))
    return out, np.array(info)
