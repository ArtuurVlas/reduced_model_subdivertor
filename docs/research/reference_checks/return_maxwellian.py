"""How well does one Maxwellian per gate (flux, T, drift along the normal and the gate) describe the molecules that return through it?
Test: mean normal and tangential speed and energy of the returning half-range distribution, against a Maxwellian at rest with the same mean energy."""
import sys
from pathlib import Path
import numpy as np
W = str(Path(__file__).resolve().parents[3]); sys.path.insert(0, W)
from radiosity.geometry import load_geometry
from collisions import dvm
geo = load_geometry(W + "/geometries/jt60sa_subdivertor.toml"); A = {"gate1": .5, "gate2": .5}; m = None
for Kn in map(float, sys.argv[1:]):
    n, rate = 9e19 / min(Kn, 10), 0 if np.isinf(Kn) else dvm.RATE_EIRENE
    s = dvm.solve(geo, .015, {"gate1": {"n": n, "T": 1500., "V": (-500., -500., 0.)}, "gate2": {"n": n, "T": 1000., "V": (300., -500., 0.)}}, rate=rate, absorbance=A,
                  T_reflect={g: 300. for g in A}, D=48, S=16, mesh=m, accelerate=rate > 0, tol=1e-5); m = s["mesh"]; P = m.panels
    for g in A:
        r = s["gates"][g]; k = r["panels"]; f = r["flux"]; tot = f.sum()
        d = P["p1"][k[0]] - P["p0"][k[0]]; L = np.hypot(*d); nor = np.array([d[1], -d[0]]) / L      # normal and tangent of the straight gate
        e = np.stack([np.cos(r["angle"]), np.sin(r["angle"])]); vn, vt = (nor @ e)[:, None] * r["speed"], (d / L @ e)[:, None] * r["speed"]
        sgn = np.sign((f * vn).sum()); mn, mt, E = sgn * (f * vn).sum() / tot, (f * vt).sum() / tot, (f * r["energy"]).sum() / tot
        T = E / (2 * dvm.K_B); vm = np.sqrt(np.pi * dvm.K_B * T / 2 / dvm.M_D2)               # flux-weighted mean normal speed at rest
        prof = f.sum((1, 2)) / np.hypot(*(P["p1"][k] - P["p0"][k]).T)
        print("Kn %g %s: T %.0f K, normal speed / that of a Maxwellian at rest %.3f, tangential / same %.3f, flux along the gate min..max / mean %.2f..%.2f" % (Kn, g, T, mn / vm, mt / vm, prof.min() / prof.mean(), prof.max() / prof.mean()), flush=True)
