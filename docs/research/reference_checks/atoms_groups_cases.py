"""D and D2 below the gates, with and without temperature groups (atoms.solve, ratio), against the particle simulations of atoms_dsmc.py: all cases of the note 2026-12-26-atoms-results and new ones.
Run from the root: python3 docs/research/reference_checks/atoms_groups_cases.py <out folder> <now|ratio> <shape:case> ...   (all, new, review: those lists; 2t: ratio 2, products sorted by temperature alone, as before the review). One json per case; atoms_groups_table.py makes the table."""
import glob, json, pickle, sys, time, warnings
from pathlib import Path
import numpy as np
sys.path[:0] = [".", str(Path(__file__).parent)]
import atoms_dsmc as A
from collisions import atomgroups, atoms, dvm, gas
from radiosity.geometry import load_geometry
from radiosity.mesh import build_mesh
REF = "/scratch/leuven/380/vsc38070/claude_keep/atoms_groups/ref"          # the same simulations with a time step 4 times shorter, and half of the samples after the collisions (atoms_groups_steps.py)
NEW = ["box_mixed:new1", "box:new2", "step:new3"]
REVIEW = ["jt60sa_subdivertor:rev1", "step:rev2", "box_mixed:rev3", "box:rev4", "box:rev5"]
SIZE = {"box_mixed": (.025, 200000, 6000), "box": (.025, 200000, 4000), "step": (.025, 200000, 5000), "jt60sa_subdivertor": (.02, 300000, 6000)}
ALL = [f"box:{x}" for x in ("none", "none_fixed", "thin", "medium", "hot", "dense", "cool", "sticky", "medium_no_d2d2", "mine1", "mine1_only_dd2", "mine2", "mine3")] + ["step:medium"] + [f"jt60sa_subdivertor:{x}" for x in ("thin", "medium", "dense")]


def case(shape, which):
    """what goes in, and the kept particle simulation (made if there is none)"""
    h, N, steps = SIZE[shape]
    N, steps = (120000, 8000) if which.startswith("mine") else (N, steps)
    if which == "new2": h, N, steps = .00625, 400000, 48000                      # finer than needed: taken for a free path of 5 mm, which is wrong (44 mm for D2, 118 mm for D: the review). 25 mm gives the same within 0.2 %
    if which == "rev5": h, N, steps = .00625, 400000, 35000                      # meant: free path of D2 7 to 9 mm (at the gates). Found: 17 mm for D2, 32 mm for D (medians, atoms_groups_path.py), Knudsen number 0.03 and 0.06
    geo = A.with_plate(shape) if shape.startswith("box") else load_geometry(f"geometries/{shape}.toml")
    P, nodes, tri, _ = build_mesh(geo, h); mesh = dvm.Mesh(nodes, tri, P, 24)
    gates, D, wall, pairs, *z = A.CASES[which]
    kept = glob.glob(f"{REF}/{shape}_{which}_dt*_1.pkl") or glob.glob(str(A.STORE / f"{shape}_{h * 1e3:g}mm_{which}_{N}_{steps}_1_*.pkl"))                 # the first ones: T of D2 up to 6 % too low (sampled before the collisions of a step), the rest within 0.4 %
    return geo, h, mesh, gates, D, wall(), pairs, z[0] if z else .3, (pickle.loads(Path(kept[0]).read_bytes()) if kept else None), N, steps


def numbers(s, sim, w):
    m, d = sim["fractions"]; ms, ds = sim["species"]; e = ["pumped", *sim["exits"][1:]]; pc = lambda a, b: 100 * (a / b - 1); av = np.average; o = {}
    for i, g in enumerate(e): o[g], o[g + " +-"], o["D " + g], o["D2 " + g] = pc(s["fractions"][g], m[i]), 100 * d[i] / m[i], pc(s["D"][g], ms[0][i]), pc(s["D2"][g], ms[1][i])
    for k, name, y in ((0, "D", s["atoms"]), (1, "D2", s)):
        N, T = sim["n"][k], sim["T"][k]
        o["n " + name], o["T " + name], o["rms n " + name] = pc(av(y["n"], weights=w), av(N, weights=w)), pc(av(y["T"], weights=w * y["n"]), av(T, weights=w * N)), 100 * np.sqrt(av((y["n"] / np.maximum(N, 1) - 1)**2, weights=w * N))
    return o


if __name__ == "__main__":
    out, how, *names = sys.argv[1:]; Path(out).mkdir(parents=True, exist_ok=True)
    for name in ({'all': ALL, 'new': NEW, 'review': REVIEW}.get(names[0], names)):
        shape, which = name.split(":"); geo, h, mesh, gates, D, wall, pairs, z, sim, N, steps = case(shape, which)
        if sim is None: print(name, "no simulation, make it first (atoms_groups_steps.py)"); continue
        kw = {} if how == "now" else dict(ratio=float(how.rstrip("t"))); atomgroups.AtomGroups.by_energy = not how.endswith("t")
        t = time.time()
        with warnings.catch_warnings(record=True) as said:
            warnings.simplefilter("always"); warnings.simplefilter("ignore", ResourceWarning)
            try: s = atoms.solve(geo, h, gates, atoms=D, collisions="real" if pairs else "none", reflection=wall, mesh=mesh, pairs=pairs or atoms.PAIRS, rate=gas.self_rate, zeta_pump=z, **kw)
            except Exception as e: print(name, how, "FAILS", repr(e), flush=True); continue
        t = time.time() - t
        o = numbers(s, sim, mesh.area); x = s.get("exchange", {"energy": (1, 1), "momentum": (np.ones(2), np.ones(2))})
        o.update(name=name, how=how, time=t, rounds=s["rounds"], passes=s.get("passes"), balance=s["balance"], groups=len(s["atoms"].get("groups", [1])), energy=x["energy"][1] / x["energy"][0] - 1, warnings=[str(v.message) for v in said],
                 values={g: s["fractions"][g] for g in s["fractions"]})
        json.dump(o, open(f"{out}/{shape}_{which}_{how}.json", "w"), indent=1)
        print(f"{name:28s} {how:5s} {t:5.0f} s  pumped {o['pumped']:+.1f}  D {o['D pumped']:+.1f}  gates {o['gate1']:+.1f} {o['gate2']:+.1f}  n D {o['n D']:+.1f}  n D2 {o['n D2']:+.1f}  T D {o['T D']:+.1f}  T D2 {o['T D2']:+.1f}  | groups {o['groups']} rounds {s['rounds']} passes {o['passes']} balance {s['balance']:.5f} energy {o['energy']:+.1e}", *o["warnings"], flush=True)
