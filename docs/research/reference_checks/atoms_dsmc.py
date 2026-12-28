"""D and D2 below the gates: collisions/atoms.py against a particle simulation of the Boltzmann equation with the same cross sections and walls (atoms_dsmc.c).
Run from the root: python3 docs/research/reference_checks/atoms_dsmc.py <geometry> <mesh size [m]> <case> <particles> <steps> [seed] [flat] [first], case: a name from CASES.
flat: g Q(g) of D with D2 the same at every speed, in model and simulation; first: a plain Maxwellian after a D-D2 collision."""
import ctypes, hashlib, os, pickle, subprocess, sys, tempfile, time
from math import sqrt
from pathlib import Path
import numpy as np
sys.path.insert(0, ".")
from collisions import atoms, dvm, gas
from collisions.atoms import M_D, M_D2, EV, Reflection
from radiosity.constants import K_B
from radiosity.gatesource import complete_absorbance, inflow_per_length
from radiosity.geometry import box_geometry, check_geometry, load_geometry
from radiosity.mesh import build_mesh
from radiosity.solver import panel_zeta
STORE = Path("/scratch/leuven/380/vsc38070/claude_keep/atoms/dsmc")
SRC = Path(__file__).with_name("atoms_dsmc.c")
TRIM = "/data/leuven/380/vsc38070/solps-iter/modules/Eirene/Database/Surfacedata/TRIM/"
q = lambda x: x.ctypes.data_as(ctypes.c_void_p)
a = lambda x, t=float: np.ascontiguousarray(x, t)


def library():
    so = Path(tempfile.gettempdir()) / f"atoms_dsmc_{os.getuid()}_{hashlib.sha1(SRC.read_bytes()).hexdigest()[:12]}.so"
    if not so.exists():
        tmp = so.with_suffix(f".{os.getpid()}.so")
        subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-shared", "-fPIC", str(SRC), "-o", str(tmp), "-lm"], check=True)
        os.replace(tmp, so)
    lib = ctypes.CDLL(str(so)); lib.run.restype = ctypes.c_long
    return lib


def rates_table(pairs=atoms.PAIRS, cross="phelps", own=None):
    """(3, 500): g Q(g) for D-D, D-D2, D2-D2, and log g of the first and the step."""
    lg = np.linspace(np.log(20.0), np.log(1e6), 500); g = np.exp(lg)
    one = [atoms.speed_rate(atoms.CROSS_OWN, M_D / 2)(g), atoms.speed_rate(atoms.CROSS_PAIR[cross], M_D * 2 / 3)(g), gas.speed_rate(g)]
    return np.array([y * (k in pairs) for y, k in zip(one, ("D-D", "D-D2", "D2-D2"))]), lg[0], lg[1] - lg[0]


def simulate(mesh, gates, D, *, n_mean, particles, steps, dt, reflection=None, zeta_pump=0.3, T_wall=300.0, pairs=atoms.PAIRS, cross="phelps", seed=1, batches=10, came=({}, {}), released=None, absorbance=None):
    """came: gate -> D, and gate -> D2, that come in one by one (arguments arriving_atoms and arriving of atoms.solve) instead of the gas of that gate; released: D2 set free per panel [1/(m^2 s)] at T_wall. absorbance: as atoms.solve.
    n_mean: expected density of D and D2 together [1/m^3], sets the weight. Fractions of nuclei as in atoms.solve, with their error; fields per triangle."""
    P, w, B, K = mesh.panels, mesh.area, mesh.B, mesh.K
    label, l, c = P["label"], ctypes.c_long, ctypes.c_double
    src = [(b, inflow_per_length({"V": np.zeros(3), **x, "T": x["T"] * (2 if s == 0 else 1)}, P["normal"][b]) * P["length"][b], sqrt(2 * K_B * x["T"] / (M_D, M_D2)[s]), np.zeros(3) + x.get("V", 0), s)
           for s, gg in enumerate((D, gates)) for g, v in gg.items() if g not in came[s] for x in v for b in np.flatnonzero(label == g)]
    # inflow_per_length is for D2: D of temperature T has the speeds of D2 of 2 T
    if released is not None: src += [(b, released[b] * P["length"][b], sqrt(2 * K_B * T_wall / M_D2), np.zeros(3), 1) for b in np.flatnonzero(released > 0)]
    one = []                                            # every particle on the panel where it crosses
    for s, cc in enumerate(came):
        for g, y in cc.items():
            k = np.flatnonzero(label == g); e = P["p1"][k] - P["p0"][k]; t = np.einsum("nkd,kd->nk", np.asarray(y["place"], float)[:, None] - P["p0"][k], e) / (e**2).sum(1); far = np.abs(t - .5); j = far.argmin(1); r = np.arange(len(j))
            one.append((k[j], P["p0"][k][j] + np.clip(t[r, j], 1e-6, 1 - 1e-6)[:, None] * e[j], np.asarray(y["velocity"], float), np.full(len(j), s), np.asarray(y["strength"], float)))
    one = [np.concatenate(x) for x in zip(*one)] if one else [np.zeros(1), np.zeros((1, 2)), np.zeros((1, 3)), np.zeros(1), np.zeros(1)]; some = any(came); amount = one[4].sum(); up = np.zeros((2, B))
    if not src: src = [(0, 0.0, 1.0, np.zeros(3), 0)]
    z = panel_zeta(P, zeta_pump, complete_absorbance(P, absorbance, zeta_pump)); Wt = n_mean * w.sum() / particles; skip = steps // 4
    pc = np.empty(B, np.int32); k, i = np.nonzero(mesh.nb < 0); pc[-1 - mesh.nb[k, i]] = k
    tab, lg0, dlg = rates_table(pairs, cross); r = reflection; kind = 0 if r is None else 1 if r.fixed is not None else 2; t2 = (r.E, r.angle, r.chance, r.quantile) if kind == 2 else (np.zeros(2),) * 4
    ab, st, ar, mom, info = np.zeros((batches, 2, B)), np.zeros(B), np.zeros(B), np.zeros((2, K, 5)), np.zeros(5)
    x = [a(mesh.xy), a(mesh.tri, np.int32), a(mesh.nb, np.int32), a(w), a(P["p0"]), a(P["p1"]), a(P["normal"]), pc, a(np.stack([z, z])), np.full(B, sqrt(2 * K_B * T_wall / M_D2)),
         a([s[0] for s in src], np.int32), a([s[1] for s in src]), a([s[2] for s in src]), a([s[3] for s in src]), a([s[4] for s in src], np.int32), a([M_D, M_D2]), a(tab), *(a(y) for y in t2)]
    y = [q(v) for v in x]; O = [a(one[0], np.int32), a(one[1]), a(one[2]), a(one[3], np.int32), a(np.cumsum(one[4]) / max(amount, 1e-300))]
    N = library().run(l(seed), l(steps), l(skip), c(dt), c(Wt), l(K), *y[:4], l(B), *y[4:10], l(len(src)), *y[10:15], y[15], l(tab.shape[1]), c(lg0), c(dlg), y[16],
                      l(kind), c(r.fixed[0] if kind == 1 else 0), c(r.fixed[1] if kind == 1 else 0), c(r.lowest if r else 0), c(EV), l(len(t2[0])), y[17], l(len(t2[1])), y[18], y[19], y[20],
                      l(batches), q(ab), q(st), q(ar), q(mom), q(info), l(int(4 * particles)), *((None, None) if mesh.plate is None else (q(mesh.plate), q(mesh.through))),
                      l(len(one[0]) if some else 0), *(q(v) for v in O), c(amount), q(up))
    if N < 0:
        raise RuntimeError("too many particles")
    exits = ["pump", *sorted({s for s in label if s.startswith("gate")})]
    o = np.stack([ab[:, :, label == e].sum(2) for e in exits], 2) * np.array([1, 2])[None, :, None]              # (batches, D or D2, exits), in nuclei
    f = o / o.sum((1, 2), keepdims=True); m = lambda f: (f.mean(0), f.std(0, ddof=1) / sqrt(batches))
    n = mom[..., 0] * Wt / w / (steps - skip); n1 = np.maximum(mom[..., 0], 1); u = mom[..., 1:3] / n1[..., None]; T = np.array([[M_D], [M_D2]]) / (3 * K_B) * (mom[..., 3] / n1 - (u**2).sum(-1))
    inn = sum(s[1] * (1, 2)[s[4]] for s in src) + (one[4] * (1 + one[3])).sum()
    energy = {e: 0.5 * np.array([M_D, M_D2]) * up[:, label == e].sum(1) * Wt / (dt * (steps - skip)) for e in exits}               # [W/m] as D and as D2
    return {"exits": exits, "fractions": m(f.sum(1)), "species": m(f), "energy": energy, "n": n, "T": T, "u": u, "balance": o.sum() * Wt / (inn * dt * (steps - skip)), "particles": info[:2], "met": info[2:] * Wt / (dt * (steps - skip)),
            "arrive": ar * Wt / (dt * (steps - skip)), "stuck": st * Wt / (dt * (steps - skip))}


REST = {"V": np.zeros(3)}
def case(n2, T2, n1, T1):
    return {g: [{"n": n2, "T": T2, **REST}] for g in ("gate1", "gate2")}, {g: [{"n": n1, "T": T1, **REST}] for g in ("gate1", "gate2")}
def uneven(D2, D):
    """[(gate, n, T), ...] for each gas: another gas at each gate"""
    return tuple({f"gate{i}": [{"n": n, "T": T, **REST} for k, n, T in x if k == i] for i in (1, 2) if any(k == i for k, _, _ in x)} for x in (D2, D))
W = lambda: Reflection(table=TRIM + "D_on_W", lowest=1.0)
# D2 in, D in, walls. Free path of 300 K D2 at 1e19: about 0.1 m
CASES = {"none": (*case(1e19, 300., 5e18, 11600.), W, ()), "none_fixed": (*case(1e19, 300., 5e18, 11600.), lambda: Reflection(fixed=(.1, .1)), ()), "thin": (*case(3e18, 300., 1e18, 11600.), W, atoms.PAIRS), "medium": (*case(1e19, 300., 5e18, 11600.), W, atoms.PAIRS),
         "hot": (*case(1e19, 300., 2e18, 58000.), W, atoms.PAIRS), "dense": (*case(4e19, 300., 2e19, 11600.), W, atoms.PAIRS), "cool": (*case(1e19, 300., 1e19, 1000.), W, atoms.PAIRS), "sticky": (*case(1e19, 300., 5e18, 11600.), lambda: None, atoms.PAIRS), "medium_no_d2d2": (*case(1e19, 300., 5e18, 11600.), W, ("D-D2", "D-D")),
         # chosen by the reviewer after the model was finished
         "mine1": (*uneven([(1, 2e19, 900.), (2, 5e18, 300.)], [(1, 8e18, 34800.), (2, 1e18, 3000.)]), lambda: Reflection(fixed=(.5, .6)), atoms.PAIRS, .1),
         "mine2": (*uneven([(1, 3e19, 300.), (2, 3e19, 300.)], [(1, 3e18, 58000.)]), W, atoms.PAIRS, .5),
         "mine3": (*uneven([(1, 2e18, 500.), (2, 2e19, 500.)], [(1, 3e19, 5000.), (2, 3e18, 5000.)]), lambda: Reflection(fixed=(.8, .9)), atoms.PAIRS, .2)}
# chosen on 2026-12-28 with the temperature groups for D finished, before any of them was run: two hot gases at a gate and half transparent plates; dense gas (first called near a fluid: wrong, Knudsen number about 0.1); hot D2 that heats colder D
CASES.update(new1=(*uneven([(1, 5e18, 300.), (2, 1.5e19, 1500.)], [(1, 1e19, 23200.), (2, 2e19, 800.)]), W, atoms.PAIRS, .3), new2=(*uneven([(1, 8e19, 300.), (2, 4e19, 600.)], [(2, 3e19, 11600.)]), lambda: Reflection(fixed=(.3, .5)), atoms.PAIRS, .1),
             new3=(*uneven([(1, 2e19, 300.), (1, 2e18, 20000.)], [(2, 1e19, 3000.)]), W, atoms.PAIRS, .3))
# chosen on 2026-12-28 after the review, before the sorting of products was changed in the code and before any of them was run (design note, "Change after the review"):
# rev1: a slanted beam of D, 15 000 m/s and 2000 K, and D2 with a drift, for the JT-60SA shape. rev2: two D gases far apart in temperature, weak reflection, weak pump, for the step. rev3: more D than D2, no reflection, half
# transparent plates (box_mixed). rev4: D2 that streams in faster than sound, with D of 1 eV (box). rev5: near a fluid, meant to have a Knudsen number between 0.01 and 0.02 (box); found afterwards: 0.03 for D2, 0.06 for D
def stream(speed, angle, normal):
    """velocity [m/s] at an angle [degrees] from the direction normal into the room"""
    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle)); return speed * np.array([c * normal[0] - s * normal[1], c * normal[1] + s * normal[0], 0.])
def one(n, T, V=(0., 0., 0.)): return [{"n": n, "T": T, "V": np.array(V, float)}]
CASES.update(rev1=({"gate1": one(1e19, 300.), "gate2": one(1.5e19, 600., stream(1500., 0., (.51, -.86)))}, {"gate1": one(3e18, 2000., stream(15000., 35., (-.73, -.69)))}, W, atoms.PAIRS, .3),
             rev2=(*uneven([(1, 4e19, 300.), (2, 1.5e19, 300.)], [(1, 6e18, 34800.), (2, 1e19, 3500.)]), lambda: Reflection(fixed=(.2, .3)), atoms.PAIRS, .05),
             rev3=(*uneven([(1, 5e18, 800.)], [(2, 2e19, 23200.)]), lambda: None, atoms.PAIRS, .6),
             rev4=({g: one(2.5e19, 400., (1000., -2000., 0.)) for g in ("gate1", "gate2")}, {"gate2": one(5e18, 11600.)}, W, atoms.PAIRS, .5),
             rev5=(*uneven([(1, 4e20, 300.), (2, 2e20, 600.)], [(1, 6e19, 5800.)]), W, atoms.PAIRS, .2))
CASES["mine1_only_dd2"] = (*CASES["mine1"][:3], ("D-D2",), .1)
atoms.CROSS_PAIR["flat"] = (np.array([.01, 1.]), 5.5e-20 / np.sqrt([.01, 1.]))                                    # the size of Phelps at 1 eV; for such a rate the exchange in Pair holds for any distribution


def with_plate(name):
    """box: no plate. box_plate: a half transparent plate across the room between the gates and the pump. box_mixed: a bent one with an end free in the gas, 0.8 from the front and 0.1 from behind, and a
    pump plate 30 mm above the bottom that catches from the front (above) and is open from behind"""
    g = box_geometry()
    if name == "box_plate": g["plates"] = [{"name": "grid", "role": "wall", "points": np.array([[0, 0], [.5, .5]]), "through": (.5, .5)}]
    if name == "box_mixed": g["plates"] = [{"name": "grid", "role": "wall", "points": np.array([[0, .5], [.2, .25], [.35, .3]]), "through": (.8, .1)}, {"name": "sieve", "role": "pump", "points": np.array([[.1, .03], [.45, .06]]), "through": (0., 1.)}]
    check_geometry(g, name); return g


def compare(name, h, which, particles, steps, seed=1, cross="phelps", **kw):
    geo = with_plate(name) if name.startswith("box") else load_geometry(f"geometries/{name}.toml"); P, nodes, tri, _ = build_mesh(geo, h); mesh = dvm.Mesh(nodes, tri, P, 24); w = mesh.area
    gates, D, wall, pairs, *z = CASES[which]; z = z[0] if z else 0.3; wall = wall(); t = time.time()
    s = atoms.solve(geo, h, gates, atoms=D, collisions="real" if pairs else "none", reflection=wall, mesh=mesh, pairs=pairs or atoms.PAIRS, rate=gas.self_rate, zeta_pump=z, cross=cross, **kw); t1 = time.time() - t; t = time.time()
    n_mean = np.average(s["n"] + s["atoms"]["n"], weights=w); path = 1 / (np.average(s["n"], weights=w) * 25e-20)
    kept = STORE / f"{name}_{h * 1e3:g}mm_{which}{'' if cross == 'phelps' else '_' + cross}_{particles}_{steps}_{seed}_{hashlib.sha1(SRC.read_bytes()).hexdigest()[:8]}.pkl"             # the simulation does not depend on the model
    if kept.exists():
        sim = pickle.loads(kept.read_bytes())
    else:
        sim = simulate(mesh, gates, D, n_mean=n_mean, particles=particles, steps=steps, dt=0.3 * min(h, path) / 1100., reflection=wall, pairs=pairs, seed=seed, zeta_pump=z, cross=cross)
        STORE.mkdir(parents=True, exist_ok=True); kept.write_bytes(pickle.dumps(sim))
    e = ["pumped", *sim["exits"][1:]]
    print(f"{name} {h * 1e3:g} mm, {which}: D2 {n_mean:.3g} /m3, {sim['particles'].round(-3)} particles, balance {sim['balance']:.4f}, model {t1:.1f} s in {s['rounds']} rounds, simulation {time.time() - t:.0f} s")
    for k, z in ((None, "all"), (0, "D"), (1, "D2")):
        m, d = (x if k is None else x[k] for x in sim["fractions" if k is None else "species"]); y = s["fractions"] if k is None else s[("D", "D2")[k]]
        print(f"   {z:3s} " + "  ".join(f"{g} {y[g]:.4f} | {m[i]:.4f} +- {d[i]:.4f} ({100 * (y[g] / m[i] - 1):+.1f} %)" for i, g in enumerate(e)))
    for k, z, y in ((0, "D", s["atoms"]), (1, "D2", s)):
        N, T = sim["n"][k], sim["T"][k]
        print(f"   {z:3s} density {np.average(y['n'], weights=w):.4g} | {np.average(N, weights=w):.4g} ({100 * (np.average(y['n'], weights=w) / np.average(N, weights=w) - 1):+.1f} %), rms {100 * sqrt(np.average((y['n'] / np.maximum(N, 1) - 1)**2, weights=w * N)):.1f} %"
              f"  T {np.average(y['T'], weights=w * y['n']):.0f} | {np.average(T, weights=w * N):.0f} K")
    if "met" in s: print(f"   D2 hit by D: energy given {s['exchange']['energy'][1]:.4g} W/m, {s['met']:.3g} pairs | {sim['met'][1]:.3g} collisions")
    return s, sim


if __name__ == "__main__":
    v = sys.argv[1:]
    if "first" in v:
        meet = atoms.Pair.__call__
        atoms.Pair.__call__ = lambda s, a, b: [(*x[:3], None, None) for x in meet(s, a, b)]
    compare(v[0], float(v[1]), v[2], int(float(v[3])), int(v[4]), *(int(x) for x in v[5:6] if x.isdigit()), cross="flat" if "flat" in v else "phelps")
