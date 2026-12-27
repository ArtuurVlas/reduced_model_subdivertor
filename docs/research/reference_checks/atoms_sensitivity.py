"""What matters for D next to D2 below the JT-60SA gates (cases of atoms_dsmc.py): cross section, EIRENE's rates, which pairs collide, and the grids of the solver.
Run from the root: python3 docs/research/reference_checks/atoms_sensitivity.py <case> [grids]"""
import sys, time
import numpy as np
which, grids = sys.argv[1], "grids" in sys.argv; sys.argv = sys.argv[:1]; sys.path[:0] = [".", "docs/research/reference_checks"]
from atoms_dsmc import CASES, atoms, dvm, build_mesh, load_geometry
geo = load_geometry("geometries/jt60sa_subdivertor.toml"); gates, D, wall, *_ = CASES[which]; wall = wall(); first = None


def run(name, h=.02, dirs=24, **kw):
    global first
    P, nodes, tri, _ = build_mesh(geo, h); m = dvm.Mesh(nodes, tri, P, dirs); t = time.time(); s = atoms.solve(geo, h, gates, atoms=D, reflection=wall, mesh=m, D=dirs, **{"collisions": "real", **kw})
    x = np.array([s["fractions"]["pumped"], s["D"]["pumped"], s["fractions"]["gate1"], s["fractions"]["gate2"], np.average(s["n"], weights=m.area), np.average(s["atoms"]["n"], weights=m.area), np.average(s["T"], weights=m.area * s["n"])]); first = x if first is None else first
    e = s.get("exchange", {"energy": (0, 0)})["energy"]
    print(f"{which:7s} {name:42s} pumped {x[0]:.4f} ({100 * (x[0] / first[0] - 1):+5.1f} %)  as D {x[1]:.4f} ({100 * (x[1] / first[1] - 1):+5.1f} %)  D2 {x[4]:.4g} ({100 * (x[4] / first[4] - 1):+5.1f} %) {x[6]:4.0f} K  D {x[5]:.4g} ({100 * (x[5] / first[5] - 1):+5.1f} %)  energy D -> D2 {e[0]:.4g}, arrives {e[1]:.4g} W/m  {s['rounds']} rounds {time.time() - t:.0f} s", flush=True)


run("real")
if grids:
    run("cells 14 mm", h=.014); run("cells 28 mm", h=.028); run("48 directions", dirs=48); run("8 angles to the plane", P=8); run("tol 1e-6", tol=1e-6)
else:
    run("real, D-D2 cross section of the IAEA volume", cross="iaea"); run("EIRENE's rates", collisions="eirene"); run("EIRENE, isotope factor 1 both ways", collisions="eirene", symmetric=True); run("EIRENE, isotope factor 1/2 both ways", collisions="eirene", symmetric=0.5)
    run("real, without D-D", pairs=("D2-D2", "D-D2")); run("real, without D-D2", pairs=("D2-D2", "D-D")); run("no collisions", collisions="none")
