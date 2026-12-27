"""Does the rotation of D2 matter? Particle simulation with rotational energy (rotation_dsmc.c), with the cross section of hot_molecules/cross_section.json (same viscosity with and without rotation).
Z = rotational collision number in Jeans' equation dT_rot/dt = (T_trans - T_rot) / (Z t_c), t_c the time between two collisions of a molecule. In a Borgnakke-Larsen collision both molecules
take part, so the share of inelastic collisions is phi = (a + 2) / (a Z), a = mean relative energy in a collision / kT (3/2 for Maxwell molecules): derived in phi_of, checked by "relax".
  Z = inf   no exchange. The motion is then exactly that of a gas without rotation: this run is the reference, its rotational energy is only carried along.
  Z = 150   D2 at 300 K (measured: H2 300-400 at 295-1073 K, D2 about half of it).      Z = fast   every collision is inelastic: Z about 2, no gas is faster.
Usage (from the root): python3 docs/research/reference_checks/rotation_dsmc.py relax | plates [shares of inelastic collisions to run] | conductivity
                       python3 docs/research/reference_checks/rotation_dsmc.py case <name> <Kn> <Z> <rotation of the inflow: eq, cold> <mesh [m]> <molecules> <steps> <seed> <outfile.jsonl>
Names: cold (all 300 K), hot12 (12 % of the inflow at 20000 K), inflow812, walls812. Gates take all that arrives, the pump 0.3 of it, as in all_models_dsmc.py."""
import ctypes, json, os, subprocess, sys, tempfile, time
from math import gamma, inf, pi, sqrt
from pathlib import Path
import numpy as np
W = Path(__file__).resolve().parents[3]; sys.path.insert(0, str(W)); HERE = Path(__file__).resolve().parent
from radiosity.constants import K_B, M_D2
EV = 1.602176634e-19; l, c = ctypes.c_long, ctypes.c_double; q = lambda x: x.ctypes.data_as(ctypes.c_void_p); arr = lambda x, t=float: np.ascontiguousarray(x, t)


def library():
    so = tempfile.mktemp(suffix=".so"); subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-shared", "-fPIC", str(HERE / "rotation_dsmc.c"), "-o", so, "-lm"], check=True)
    lib = ctypes.CDLL(so); lib.run.restype = lib.box.restype = l; os.remove(so); return lib


LG = np.linspace(np.log(5.), np.log(8e5), 600)
def vss(alpha): return (2 / 3) / (4 * alpha / ((alpha + 1) * (alpha + 2)))          # factor on the rate that keeps the viscosity (Bird 1994)


def d2_rate():
    t = json.load(open(HERE / "hot_molecules/cross_section.json")); g = np.exp(LG)
    return g * 1e-20 * np.exp(np.interp(np.log(.5 * M_D2 * g * g / EV), np.log(t["energy"]), np.log(t["cross"])))


def power_rate(mu, T, omega, m):
    """Pair rate K(g) = K0 (g/g0)^p, p = 2 - 2 omega, isotropic, with viscosity mu at T (as audit_dsmc.py)."""
    p = 2 - 2 * omega; g0 = 2 * sqrt(K_B * T / m); return 5 * K_B * T / (8 * mu) * 3 * sqrt(pi) / (.5 * gamma((7 + p) / 2)) * (np.exp(LG) / g0)**p


def phi_of(Z, K, T, m):
    """Share of inelastic collisions for collision number Z at temperature T. One inelastic collision changes the rotational energy of the pair by 2 k (T_trans - T_rot) a / (a + 2)
    for a power law; for the table a is the mean of m g^2 / 4 over the collisions, in kT."""
    if Z == "fast": return 1.
    if Z == inf: return 0.
    y = np.linspace(.01, 6, 800); w = y**2 * np.exp(-y * y) * np.interp(np.log(y * sqrt(4 * K_B * T / m)), LG, K); a = (w * y**2).sum() / w.sum(); return (a + 2) / (a * Z)


def box(lib, K, phi, alpha, m, n, L, cells, T0, T1, Tt, Tr, dt, N, steps, skip, seed=1, batches=20, history=False):
    heat, mom, hist = np.zeros((batches, 4)), np.zeros((batches, cells, 5)), np.zeros((steps, 3)); v = lambda T: -1. if T is None else sqrt(2 * K_B * T / m); K = arr(K * vss(alpha))
    lib.box(l(seed), l(steps), l(skip), c(dt), l(N), c(n), c(L), l(cells), c(v(T0)), c(v(T1)), c(v(Tt)), c(v(Tr)**2), l(len(LG)), c(LG[0]), c(LG[1] - LG[0]), q(K), c(alpha), c(phi), l(batches), q(heat), q(mom), q(hist) if history else None)
    per = (steps - skip) / batches * dt; return heat * .5 * m * n * L / N / per, mom, hist


def relax():
    """Uniform gas, translation 400 K, rotation 100 K: against the exact exponential (Maxwell molecules, constant collision rate) and equipartition (table of D2)."""
    lib = library(); m, n, N = M_D2, 1e20, 400000; K = np.full(len(LG), 3e-16)
    tc = 1 / (n * 3e-16)
    for Z in (3.5, 20., 150.):
        dt = min(Z, 20) * tc / 100; steps = int(3 * Z * tc / dt); _, _, h = box(lib, K, phi_of(Z, K, 300., m), 1., m, n, 1., 100, None, None, 400., 100., dt, N, steps, 0, history=True)
        d = (h[:, 0] / 1.5 - h[:, 1]) / N * m / 2 / K_B; t = np.arange(steps) * dt; ok = d > 30; slope = -np.polyfit(t[ok], np.log(d[ok]), 1)[0]
        print("relax, Maxwell molecules, Z %g: rate of T_trans - T_rot %.4f of the exact (5/3) / (Z t_c); energy kept within %.1e" % (Z, slope * Z * tc / (5 / 3), abs(h.sum(1) * 0 + (h[:, 0] + h[:, 1]) / (h[0, 0] + h[0, 1]) - 1).max()), flush=True)
    K = d2_rate()
    for Z in ("fast", 20.):
        g = 3e-16; dt = .2 / (n * K.max()); _, mom, h = box(lib, K, phi_of(Z, K, 300., m), 1., m, n, 1., 100, None, None, 400., 100., dt, N, 4000, 2000, history=True)
        s = h[2000:].mean(0); print("equilibrium, D2 table, Z %s: T_trans %.2f, T_rot %.2f K, exact %.2f" % (Z, s[0] / N * m / 3 / K_B, s[1] / N * m / 2 / K_B, (3 * 400 + 2 * 100) / 5), flush=True)


def plates(*only):
    """Nitrogen between plates at 0.8 and 1.2 T0, Kn 0.1 and 1 (arXiv 2208.13335, figure of the heat flux, DSMC with VSS alpha 1.36, omega 0.74, Z_r 2.667): see rotation_plates_published.json."""
    lib = library(); m, T0, om, al = 4.65e-26, 5000., .74, 1.36; mu = 1.; pub = json.load(open(HERE / "rotation_plates_published.json")) if (HERE / "rotation_plates_published.json").exists() else {}
    vm = sqrt(2 * K_B * T0 / m); n0 = 1e20
    for Kn in (.1, 1.):
        mu = 1e-5; L = mu / (n0 * K_B * T0) * sqrt(pi * K_B * T0 / (2 * m)) / Kn; K = power_rate(mu, T0, om, m); unit = n0 * K_B * T0 * vm; nu = n0 * np.interp(np.log(2 * vm), LG, K) * vss(al)
        cells = 100 if Kn < .5 else 40; dt = min(.2 / nu, .5 * L / cells / vm); N = 200000 if Kn < .5 else 100000; steps = 40000 if Kn < .5 else 40000
        # Their Z_r = 3 tau_r / (5 mu / p) (kinetic model) means phi = 0.32; if it is the Z of the DSMC code itself, one molecule exchanging at a time, 0.51. The paper does not say which was used.
        for nm, ph in (("no exchange", 0.), ("phi 0.32", .32), ("phi 0.51", .51), ("fast", 1.)):
            if only and str(ph) not in only: continue
            h, _, _ = box(lib, K, ph, al, m, n0, L, cells, .8 * T0, 1.2 * T0, T0, T0, dt, N, steps, steps // 4); f = (h[:, :2] - h[:, 2:]) / 2 / unit
            print("plates N2 Kn %g %-13s Q_t %.5f +- %.5f  Q_r %.5f +- %.5f   published %s" % (Kn, nm, f[:, 0].mean(), f[:, 0].std() / 20**.5, f[:, 1].mean(), f[:, 1].std() / 20**.5, pub.get(str(Kn))), flush=True)


def conductivity(Kns=(10., 3., 1., .3, .1, .03)):
    """D2 between plates at 300 and 812 K (hot walls of the sub-divertor): heat with rotation over heat without, no exchange, Z = 150 and fast, isotropic scattering and VSS 1.35."""
    lib = library(); K = d2_rate(); m = M_D2; n = 1e20; from collisions.gas import viscosity_d2
    for Kn in Kns:
        T = 500.; L = viscosity_d2(T) / (n * K_B * T) * sqrt(pi * K_B * T / (2 * m)) / Kn; cells = max(30, int(6 / Kn)); v = sqrt(2 * K_B * T / m); dt = min(.15 / (n * np.interp(np.log(1.6 * v), LG, K)), .5 * L / cells / v); N = 1500 * cells; steps = 30000
        for al, runs in ((1., (("no exchange", 0.), ("Z 150", phi_of(150., K, T, m)), ("fast", 1.))), (1.35, (("no exchange", 0.), ("Z 150", phi_of(150., K, T, m))))):
            for nm, ph in runs:
                h, mom, _ = box(lib, K, ph, al, m, n, L, cells, 300., 812., 500., 500., dt, N, steps, steps // 3); f = (h[:, :2] - h[:, 2:]) / 2
                print("plates D2 300/812 K Kn %-5g alpha %.2f %-12s q_t %.1f +- %.1f  q_r %.1f +- %.1f W/m2  total/q_t %.4f" % (Kn, al, nm, f[:, 0].mean(), f[:, 0].std() / 20**.5, f[:, 1].mean(), f[:, 1].std() / 20**.5, f.sum(1).mean() / f[:, 0].mean()), flush=True)


def case(name, Kn, Z, rot, h, NP, steps, seed, out):
    from collisions import dvm
    from collisions.gas import rate_d2
    from radiosity.gatesource import complete_absorbance, inflow_per_length
    from radiosity.geometry import load_geometry
    from radiosity.mesh import build_mesh
    from radiosity.solver import panel_zeta
    geo = load_geometry(str(W / "geometries/jt60sa_subdivertor.toml")); Pn, nodes, tri, _ = build_mesh(geo, h); mesh = dvm.Mesh(nodes, tri, Pn, 24); lab, L, w = Pn["label"], Pn["length"], mesh.area; n = 9e19 / Kn
    Tw = 812. if name == "walls812" else 300.; parts = {"cold": [(1., 300.)], "walls812": [(1., 300.)], "inflow812": [(1., 812.)], "hot12": [(.88, 300.), (.12, 20000.)]}[name]
    gas = {g: [{"n": n * s * sqrt(300 / T), "T": T, "V": np.zeros(3)} for s, T in parts] for g in ("gate1", "gate2")}          # the same flux in every case
    src = [(b, inflow_per_length(x, Pn["normal"][b]) * L[b], sqrt(2 * K_B * x["T"] / M_D2), 2 * K_B * (x["T"] if rot == "eq" else 300.) / M_D2) for a, v in gas.items() for x in v for b in np.flatnonzero(lab == a)]
    r0 = dvm.solve(geo, .03, gas, rate=rate_d2, S=20, accelerate=True, D=24, T_wall=Tw); n_mean = np.average(r0["n"], weights=r0["mesh"].area); K = arr(d2_rate())
    v0 = sqrt(2 * K_B * 300 / M_D2); zeta = panel_zeta(Pn, .3, complete_absorbance(Pn, None, .3)); Wt = n_mean * w.sum() / NP; dt = .5 * h / v0 * min(1, 2 * Kn); skip = max(steps // 5, 1); nb = 20
    pc = np.empty(mesh.B, np.int32); k, i = np.nonzero(mesh.nb < 0); pc[-1 - mesh.nb[k, i]] = k; flow, mom, info = np.zeros((nb, mesh.B, 6)), np.zeros((nb, mesh.K, 5)), np.zeros(3); z = Z if Z == "fast" else float(Z); ph = phi_of(z, K, 300., M_D2)
    A = [arr(mesh.xy), arr(mesh.tri, np.int32), arr(mesh.nb, np.int32), arr(w), arr(Pn["p0"]), arr(Pn["p1"]), arr(Pn["normal"]), pc, arr(zeta), np.full(mesh.B, sqrt(2 * K_B * Tw / M_D2)), arr([s[0] for s in src], np.int32), arr([s[1] for s in src]), arr([s[2] for s in src]), arr([s[3] for s in src])]
    a = [q(x) for x in A]; t = time.time()
    N = library().run(l(seed), l(steps), l(skip), c(dt), c(Wt), l(mesh.K), *a[:4], l(mesh.B), *a[4:10], l(len(src)), *a[10:14], l(len(LG)), c(LG[0]), c(LG[1] - LG[0]), q(K), c(1.), c(ph), l(nb), q(flow), q(mom), q(info), l(int(5 * NP)))
    if N < 0: sys.exit("too many molecules")
    per = (steps - skip) / nb * dt / Wt; tot = sum(s[1] for s in src); R = {}          # everything per incoming molecule; energies in kT at 300 K
    kT = K_B * 300 / (M_D2 / 2); where = lambda s: np.isin(lab, s)
    left = np.stack([flow[:, lab == o, 0].sum(1) - (flow[:, lab == o, 3].sum(1) if o == "pump" else 0) for o in ("pump", "gate1", "gate2")], 1); fr = left / left.sum(1)[:, None]
    for i, o in enumerate(("pumped", "gate1", "gate2")): R[o] = fr[:, i]
    solid = ~where(("pump", "gate1", "gate2")); net = (flow[:, :, 1:3] - flow[:, :, 4:6]) / per / tot / kT; arrive = flow[:, :, 1:3] / per / tot / kT
    R["heat_walls_t"], R["heat_walls_r"] = net[:, solid].sum(1).T; R["heat_pump_t"], R["heat_pump_r"] = net[:, where("pump")].sum(1).T; R["up_gates_t"], R["up_gates_r"] = arrive[:, where(("gate1", "gate2"))].sum(1).T
    N_, V2 = mom[..., 0], mom[..., 3]; nn = N_ * Wt / w / ((steps - skip) / nb); Tt = M_D2 / (3 * K_B) * (V2 / N_ - (mom[..., 1]**2 + mom[..., 2]**2) / N_**2); Tr = M_D2 / (2 * K_B) * mom[..., 4] / N_
    R["n"], R["T_trans"], R["T_rot"] = (nn * w).sum(1) / w.sum(), (Tt * N_).sum(1) / N_.sum(1), (Tr * N_).sum(1) / N_.sum(1); R["p"] = (nn * Tt * w).sum(1) * K_B / w.sum()
    res = dict(case=name, Kn=Kn, Z=str(Z), rot=rot, h=h, molecules=info[0], per_cell=info[0] / mesh.K, steps=steps, seed=seed, collisions_per_molecule=2 * info[1] / (tot * dt / Wt * steps), balance=float(left.sum() / nb / per / tot), time=time.time() - t, **{k: [float(v.mean()), float(v.std(ddof=1) / nb**.5)] for k, v in R.items()})
    s = mom.sum(0); H = steps - skip; np.savez(str(Path(out).with_suffix("")) + "_%s_%g_%s_%s_%g_%d.npz" % (name, Kn, Z, rot, h, seed), n=nn, Tt=Tt, area=w)
    with open(out, "a") as f: f.write(json.dumps(res) + "\n")
    print({k: (np.round(v, 5).tolist() if isinstance(v, list) else v) for k, v in res.items()}, flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "case": case(a[1], float(a[2]), a[3], a[4], float(a[5]), float(a[6]), int(a[7]), int(a[8]), a[9])
    else: {"relax": relax, "plates": plates, "conductivity": conductivity}[a[0]](*a[1:])
