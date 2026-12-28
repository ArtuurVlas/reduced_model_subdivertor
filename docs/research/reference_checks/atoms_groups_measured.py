"""D and D2 that come in one by one, with place, velocity and strength (atoms.solve, arriving_atoms and arriving), against the particle simulation of atoms_dsmc.py with the same particles.
  beams      JT-60SA shape, walls 300 K, tungsten (TRIM), pump 0.3. D2 as in real_inflow_dsmc.py: 300 K through both gates, a slanted beam (400 K, 4500 m/s) through a third of gate 1, slanted gas (1500 K, 2500 m/s)
             through a third of gate 2. D: 1 eV through both gates, a third of the D of gate 1 a slanted beam (2000 K, 24 000 m/s: 6 eV)
  run10      what EIRENE sends down through the gates in run10 (gate_trace.sh), D and D2, walls 812 K with its reflection (0.1, 0.1), pump 0.05, gaps beside the plate shut; no D2 set free by hand: in EIRENE that came from these D sticking      run10w  the same with tungsten walls (TRIM)
Usage, from the root: python3 docs/research/reference_checks/atoms_groups_measured.py <beams|run10|run10w> sim <particles> <steps> <factor on the time step> <seed> <out file .pkl>
                      python3 docs/research/reference_checks/atoms_groups_measured.py <beams|run10|run10w> <now|ratio|gas> <mesh [m]> <out folder> <sim .pkl> ...     gas: groups of 2, but one Maxwellian per gate with the same flux, momentum and energy"""
import json, pickle, sys, time, warnings
from pathlib import Path
import numpy as np
HERE = Path(__file__).parent; sys.path[:0] = [".", str(HERE)]
import atoms_dsmc as A
from collisions import atomgroups, atoms, dvm, gas
from collisions.atoms import M_D, M_D2, Reflection
from radiosity.constants import K_B
from radiosity.gatesource import inflow_per_length
from radiosity.geometry import load_geometry
from radiosity.mesh import build_mesh
TRACED = "/scratch/leuven/380/vsc38070/coupling_test/gate_inflow/B_open"


def beams():
    from real_inflow import draw, ends
    geo = load_geometry("geometries/jt60sa_subdivertor.toml"); P = build_mesh(geo, .04)[0]; rng = np.random.default_rng(11); D2, D = {}, {}; n = 8e18
    joined = lambda v: {k: np.concatenate([x[k] for x in v]) for k in v[0]}
    for g, (part, T, v, angle), (nD, hot) in (("gate1", (.3, 400., 4500., 50.), (4e18, .5)), ("gate2", (.2, 1500., 2500., 65.), (2e18, 0))):
        a, b, m = ends(P, g); c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle)); along = (b - a) / np.hypot(*(b - a)); flux = lambda x: inflow_per_length(x, m)
        cold, beam = {"n": n, "T": 300., "V": np.zeros(3)}, {"n": 1., "T": T, "V": np.array([*(v * (c * m + s * along)), 0.])}
        beam["n"] = 3 * part / (1 - part) * flux(cold) / flux(beam)
        D2[g] = joined([draw([cold], a, b, m, 20000, rng), draw([beam], a, a + (b - a) / 3, m, 20000, rng)])
        D[g] = draw([{"n": nD, "T": 2 * 11600., "V": np.zeros(3)}], a, b, m, 20000, rng)                    # draw is for the mass of D2: D of temperature T are D2 of 2 T
        if hot:
            x = {"n": 1., "T": 4000., "V": np.array([*(24000. * (np.cos(np.radians(40)) * m - np.sin(np.radians(40)) * along)), 0.])}; y = draw([x], a, a + (b - a) / 3, m, 20000, rng)
            y["strength"] *= hot * D[g]["strength"].sum() / y["strength"].sum(); D[g] = joined([D[g], y])
    return dict(geo=geo, D=D, D2=D2, wall=Reflection(table=A.TRIM + "D_on_W", lowest=1.), T_wall=300., zeta=.3, absorbance=None, released=None, more={}, n=2e19, mesh=.02)


def run10(tungsten=False):
    from gate_flow import crossings, GATES
    keep = sys.argv; sys.argv = ["x", TRACED, "real"]; import gate_inflow as G; sys.argv = keep
    a = crossings(TRACED, G.files + G.d["skip"], species=1)[0]                              # its speeds are those of D2 with this energy
    D = {name: {"place": a[k, 1:3], "velocity": a[k, 3:6] * np.sqrt(M_D2 / M_D), "strength": G.x * a[k, 6]} for g, name in GATES.items() for k in [a[:, 0] == g]}
    return dict(geo=G.geo, D=D, D2=G.flow, wall=Reflection(table=A.TRIM + "D_on_W", lowest=1.) if tungsten else Reflection(fixed=(.1, .1)), T_wall=812., zeta=.05, absorbance={"gate_gap1": 0., "gate_gap2": 0.}, released=None,
                more={g: [{"n": 1e6, "T": 812.}] for g in ("gate_gap1", "gate_gap2")}, n=3.5e19, mesh=.02)


if __name__ == "__main__":
    which, how, *arg = sys.argv[1:]; c = beams() if which == "beams" else run10(which == "run10w"); np.set_printoptions(precision=4, suppress=True, linewidth=200); t = time.time()
    for g in c["D"]:
        for k, m in (("D", M_D), ("D2", M_D2)): y = c[k][g]; f = y["strength"].sum(); print(f"{g} {k}: {len(y['strength'])} particles, {f:.3e} /(m s), {.5 * m * (y['strength'] @ (y['velocity']**2).sum(1)) / f / atoms.EV:.3f} eV")
    if how == "sim":
        N, steps, f, seed = float(arg[0]), int(arg[1]), float(arg[2]), int(arg[3]); P, nodes, tri, _ = build_mesh(c["geo"], c["mesh"]); mesh = dvm.Mesh(nodes, tri, P, 24)
        free = None if c["released"] is None else c["released"](P); dt = f * .3 * min(c["mesh"], 1 / (c["n"] * 25e-20)) / 1100.
        s = A.simulate(mesh, c["more"], {}, n_mean=c["n"], particles=N, steps=int(steps / f), dt=dt, reflection=c["wall"], zeta_pump=c["zeta"], T_wall=c["T_wall"], seed=seed, came=(c["D"], c["D2"]), released=free, absorbance=c["absorbance"])
        s["mesh"] = (mesh.xy, mesh.tri, mesh.area); Path(arg[4]).write_bytes(pickle.dumps(s)); w = mesh.area; av = np.average
        print(which, f"{time.time() - t:.0f} s, exits", s["exits"], "nuclei", s["fractions"][0], "+-", s["fractions"][1], "as D", s["species"][0][0], "| balance %.4f, particles %s, n D %.3g D2 %.3g, T D %.0f D2 %.0f" % (s["balance"], s["particles"].round(-3), *(av(s["n"][k], weights=w) for k in (0, 1)), *(av(s["T"][k], weights=w * s["n"][k]) for k in (0, 1))), flush=True); sys.exit()
    h, out, *files = arg; h = float(h); sims = [pickle.loads(Path(f).read_bytes()) for f in files]; e = ["pumped", "gate1", "gate2"]; av = np.average
    def of_sim(s):
        i = [s["exits"].index(g) for g in ("pump", "gate1", "gate2")]; w = s["mesh"][2]
        return np.array([*s["fractions"][0][i], *s["species"][0][0][i], *(av(s["n"][k], weights=w) for k in (0, 1)), *(av(s["T"][k], weights=w * s["n"][k]) for k in (0, 1))])
    kw = dict(arriving=c["D2"], arriving_atoms=c["D"])
    if how == "gas":
        P, nodes, tri, _ = build_mesh(c["geo"], h); mesh = dvm.Mesh(nodes, tri, P, 24); kw = dict(atoms={g: [atoms.as_gas(mesh, g, x, M_D)] for g, x in c["D"].items()}); c["more"] = {**c["more"], **{g: [atoms.as_gas(mesh, g, x, M_D2)] for g, x in c["D2"].items()}}
    if how != "now": kw["ratio"] = 2. if how == "gas" else float(how.rstrip("t")); atomgroups.AtomGroups.by_energy = not how.endswith("t")
    t = time.time()
    with warnings.catch_warnings(record=True) as said:
        warnings.simplefilter("always"); warnings.simplefilter("ignore", ResourceWarning)
        s = atoms.solve(c["geo"], h, c["more"], collisions="real", reflection=c["wall"], rate=gas.self_rate, zeta_pump=c["zeta"], T_wall=c["T_wall"], absorbance=c["absorbance"], released=c["released"], **kw)
    t = time.time() - t; w = s["mesh"].area; a = s["atoms"]; x = np.array([*(s["fractions"][g] for g in e), *(s["D"][g] for g in e), av(a["n"], weights=w), av(s["n"], weights=w), av(a["T"], weights=w * a["n"]), av(s["T"], weights=w * s["n"])])
    names = ["pumped", "gate1", "gate2", "D pumped", "D gate1", "D gate2", "n D", "n D2", "T D", "T D2"]; r = np.array([of_sim(v) for v in sims]); o = 100 * (x / r.mean(0) - 1); d = 100 * r.std(0, ddof=1) / len(r)**.5 / r.mean(0) if len(r) > 1 else np.nan * o
    json.dump(dict(name=which, how=how, mesh=h, time=t, rounds=s["rounds"], balance=s["balance"], groups=len(a.get("groups", [1])), values=dict(zip(names, x)), sim=dict(zip(names, r.mean(0))), errors=dict(zip(names, o)), noise=dict(zip(names, d)), warnings=[str(v.message) for v in said]), open(f"{out}/{which}_{how}_{h * 1e3:g}mm.json", "w"), indent=1)
    print(which, how, f"{t:.0f} s, groups {len(a.get('groups', [1]))}, rounds {s['rounds']}, balance {s['balance']:.5f}:", "  ".join(f"{n} {v:+.1f}" for n, v in zip(names, o)), "| +-", d, *(str(v.message) for v in said), flush=True)
