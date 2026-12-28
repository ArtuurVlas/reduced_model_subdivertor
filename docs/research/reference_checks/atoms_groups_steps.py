"""Does the time step of the particle simulation (atoms_dsmc.py) matter? One case again with another one: python3 docs/research/reference_checks/atoms_groups_steps.py <shape:case> <factor on the time step> <seed> <out folder> [factor on the particles] [factor on the time].
Prints simulation against the kept one, and saves it."""
import pickle, sys, time
from pathlib import Path
import numpy as np
sys.path[:0] = [".", str(Path(__file__).parent)]
import atoms_dsmc as A, atoms_groups_cases as C
name, f, seed, out, *more = sys.argv[1:]; f, seed = float(f), int(seed); fn, ft = (float(more[0]) if more else 1.), (float(more[1]) if len(more) > 1 else 1.); shape, which = name.split(":")
geo, h, mesh, gates, D, wall, pairs, z, sim, N, steps = C.case(shape, which); w = mesh.area
if sim is None:             # a new case: the densities from the model; they set the weight of a particle and, in dense gas, the time step. A coarse mesh is enough for that
    P, nodes, tri, _ = C.build_mesh(geo, max(h, .05)); rough = C.dvm.Mesh(nodes, tri, P, 24)
    m = A.atoms.solve(geo, h, gates, atoms=D, reflection=wall, mesh=rough, pairs=pairs, zeta_pump=z, rate=C.gas.self_rate, ratio=2.); n1, n2 = (np.average(y, weights=rough.area) for y in (m["atoms"]["n"], m["n"]))
else: n1, n2 = (np.average(y, weights=w) for y in sim["n"])
n, path, t = n1 + n2, 1 / (n2 * 25e-20), time.time()
s = A.simulate(mesh, gates, D, n_mean=n, particles=N * fn, steps=int(steps / f * ft), dt=f * 0.3 * min(h, path) / 1100., reflection=wall, pairs=pairs, seed=seed, zeta_pump=z)
Path(out).mkdir(parents=True, exist_ok=True); Path(f"{out}/{shape}_{which}_dt{f:g}_{seed}.pkl").write_bytes(pickle.dumps(s))
if sim is None: print(name, f"new, {time.time() - t:.0f} s, balance {s['balance']:.4f}, particles", s["particles"].round(-3), "fractions", s["fractions"][0].round(4), "+-", s["fractions"][1].round(5), flush=True); sys.exit()
av = lambda s, q, k: np.average(s[q][k], weights=w * (s["n"][k] if q == "T" else 1)); pc = lambda a, b: f"{100 * (a / b - 1):+.2f}"
print(name, f"time step x {f:g}, {time.time() - t:.0f} s, against the kept simulation in %: pumped", pc(s["fractions"][0][0], sim["fractions"][0][0]), "+-", f"{100 * s['fractions'][1][0] / s['fractions'][0][0]:.2f}", "D pumped", pc(s["species"][0][0][0], sim["species"][0][0][0]),
      "n D", pc(av(s, "n", 0), av(sim, "n", 0)), "n D2", pc(av(s, "n", 1), av(sim, "n", 1)), "T D", pc(av(s, "T", 0), av(sim, "T", 0)), "T D2", pc(av(s, "T", 1), av(sim, "T", 1)), flush=True)
