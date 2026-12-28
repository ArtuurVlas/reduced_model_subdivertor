"""Numbers of the solver, one at a time: python3 docs/research/reference_checks/atoms_groups_converged.py <shape:case> ...     change in % of what the standard setting gives (groups a factor 2 apart, 24 directions, 4 angles out of the plane, tol 1e-5 -> 1e-4)"""
import sys, time, warnings
from pathlib import Path
import numpy as np
sys.path[:0] = [".", str(Path(__file__).parent)]
import atoms_groups_cases as C
from collisions import atoms, dvm, gas
from radiosity.mesh import build_mesh
warnings.simplefilter("ignore")
for name in sys.argv[1:]:
    geo, h, mesh, gates, atoms_in, wall, pairs, z, *_ = C.case(*name.split(":")); first = None
    for what, size, D, kw in (("standard", h, 24, {}), ("48 directions", h, 48, {}), ("8 angles", h, 24, {"P": 8}), ("mesh / 1.5", h / 1.5, 24, {}), ("factor 1.41", h, 24, {"ratio": 2**.5}), ("factor 1.19", h, 24, {"ratio": 2**.25})):
        P, nodes, tri, _ = build_mesh(geo, size); m = dvm.Mesh(nodes, tri, P, D); w = m.area; t = time.time(); av = np.average
        try: s = atoms.solve(geo, size, gates, atoms=atoms_in, reflection=wall, mesh=m, rate=gas.self_rate, zeta_pump=z, D=D, **{"ratio": 2., **kw})
        except Exception as e: print(name, what, "FAILS", repr(e)[:200], flush=True); continue
        a = s["atoms"]; x = np.array([s["fractions"]["pumped"], s["D"]["pumped"], av(a["n"], weights=w), av(s["n"], weights=w), av(a["T"], weights=w * a["n"]), av(s["T"], weights=w * s["n"])]); first = x if first is None else first
        print(f"{name:26s} {what:14s} {time.time() - t:5.0f} s  " + "  ".join(f"{k} {v:+.2f}" for k, v in zip(("pumped", "D pumped", "n D", "n D2", "T D", "T D2"), 100 * (x / first - 1))) + f"  | rounds {s['rounds']} balance {s['balance']:.5f}", flush=True)
