"""Is flux + normal speed + energy (3 numbers), with the speed along the gate (4), enough to hand gas over at a gate? The true inflow is a sum of Maxwellians (cold and hot gas together, with drift);
the sub-divertor is solved with it and with the single Maxwellian that has the same three numbers. Arguments: gate Kn."""
import sys
from pathlib import Path
import numpy as np
W = str(Path(__file__).resolve().parents[3]); sys.path.insert(0, W)
from collisions import dvm
from collisions.coupling import crossing_moments, maxwellian_from_flux, maxwellians_from_spectrum, return_sources
from radiosity.geometry import load_geometry
geo = load_geometry(W + "/geometries/jt60sa_subdivertor.toml"); A = {"gate1": .5, "gate2": .5}; mesh = None
nor = {"gate1": np.array([-0.725786, -0.687920]), "gate2": np.array([0.511652, -0.859193])}
M = lambda n, T, *V: {"n": n, "T": T, "V": np.array([*V, 0.])}
edges = np.concatenate([[0], np.geomspace(1e-3, 10, 60)]) * 1.602176634e-19

def spectrum(ms, normal, N=400000, seed=1):
    # energy spectrum of the flux through the gate, by sampling (EIRENE would print this)
    rng, tot = np.random.default_rng(seed), 0
    for m in ms:
        w = np.sqrt(dvm.K_B * m["T"] / dvm.M_D2); v = rng.normal(0, w, (N, 3)) + m["V"]; vn = v[:, :2] @ normal
        tot = tot + np.histogram(0.5 * dvm.M_D2 * (v**2).sum(1), edges, weights=np.clip(vn, 0, None) * m["n"] / N)[0]
    return tot

for Kn in map(float, sys.argv[1:]):
    n = 9e19 / Kn
    for name, true in (("cold + hot at rest", {"gate1": [M(.7 * n, 300., 0, 0), M(.3 * n, 3000., 0, 0)], "gate2": [M(.7 * n, 300., 0, 0), M(.3 * n, 2000., 0, 0)]}),
                       ("cold + hot, drift through and along", {"gate1": [M(.7 * n, 400., 0, 0), M(.3 * n, 2500., -1500, 200)], "gate2": [M(.7 * n, 400., 0, 0), M(.3 * n, 1500., 900, -100)]})):
        mom = {g: crossing_moments(true[g], nor[g]) for g in A}
        fit3 = {g: maxwellian_from_flux(*mom[g][:3], nor[g]) for g in A}; fit = {g: maxwellian_from_flux(*mom[g][:3], nor[g], mom[g][3]) for g in A}
        spec = {g: maxwellians_from_spectrum(edges, spectrum(true[g], nor[g]), nor[g], mom[g][1], mom[g][3]) for g in A}
        res = []
        for g in (true, fit3, fit, spec):
            s = dvm.solve(geo, .015, g, absorbance=A, T_reflect={x: 300. for x in A}, D=24, S=20, mesh=mesh, accelerate=True, tol=1e-5, T_max=4000.); mesh = s["mesh"]; res.append(s)
        ret = [[return_sources(s)[g][0] for g in A] for s in res]
        for what, s, q in zip(("true", "3 numbers", "4 numbers", "spectrum"), res, ret):
            print("Kn %g, %-36s %-9s pumped, gate 1, gate 2" % (Kn, name, what), [round(float(x), 4) for x in s["fractions"].values()], "return: T %.0f %.0f K, along the gate %.0f %.0f m/s" % (*(x["T"] for x in q), *(np.hypot(*x["V"][:2]) for x in q)), "inflow/true %.5f" % (s["inflow"] / res[0]["inflow"]), flush=True)
