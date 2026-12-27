"""Slanted hot beams next to cold gas, handed over molecule by molecule: collisions/groups.py against particle simulation with real pair collisions (audit_dsmc.c, cross section of collisions/gas.py).
JT-60SA shape, open gates, walls 300 K, pump 0.3. Cold gas (300 K) through both gates; through the first third of gate 1 a beam of 400 K, 4500 m/s, 50 degrees from straight in; through the first third of gate 2
gas of 1500 K that drifts with 2500 m/s, 65 degrees from straight in. The beams bring 30 and 20 % of the molecules of their gate. No Maxwellian that is even along the gate can say this.
The simulation makes its inflow itself, panel by panel; the solver gets molecules drawn from the same gas by other code (real_inflow.draw). Its cold group has here the viscosity of the same cross section (self_rate), 5-8 %
above the measured one, so that both have the same gas.
Usage: real_inflow_dsmc.py sim <Kn> <mesh m> <molecules> <steps> <seed> <time step factor> <file.npz>       real_inflow_dsmc.py compare <Kn> <file.npz> ...     (env.sh)"""
import ctypes, subprocess, sys, tempfile, time
from math import sqrt
import numpy as np
from real_inflow import W, draw, ends, numbers, rule
from collisions import dvm, groups
from collisions.gas import rate_d2, self_rate, speed_rate
from radiosity.constants import K_B, M_D2
from radiosity.gatesource import complete_absorbance, inflow_per_length
from radiosity.geometry import load_geometry
from radiosity.mesh import build_mesh
from radiosity.solver import panel_zeta
GEO, PART = load_geometry(W / "geometries/jt60sa_subdivertor.toml"), 1 / 3
BEAMS = {"gate1": (.3, 400., 4500., 50.), "gate2": (.2, 1500., 2500., 65.)}         # part of the flux of the gate, T, speed, degrees from straight in


def sources(P, Kn):
    """gate -> [(Maxwellian, end points)]: cold gas on the whole gate, beam on the first third"""
    L = .5; n = sqrt(2 * K_B * 300 / M_D2) / rate_d2(300.) / L / Kn; out = {}           # free path of the cold gas over 0.5 m
    for g, (part, T, v, angle) in BEAMS.items():
        a, b, m = ends(P, g); c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle)); V = np.array([*(v * (c * m + s * (b - a) / np.hypot(*(b - a)))), 0.])
        cold, beam = {"n": n, "T": 300., "V": np.zeros(3)}, {"n": 1., "T": T, "V": V}
        beam["n"] = part / (1 - part) * inflow_per_length(cold, m) / (inflow_per_length(beam, m) * PART)
        out[g] = [(cold, a, b, m), (beam, a, a + PART * (b - a), m)]
    return out


def simulate(Kn, h, NP, steps, seed, DT, out):
    P, nodes, tri, _ = build_mesh(GEO, h); mesh = dvm.Mesh(nodes, tri, P, 4); lab, w = P["label"], mesh.area; src = []
    for g, v in sources(P, Kn).items():
        for x, a, b, m in v:
            d = (b - a) / ((b - a) @ (b - a)); assert abs(P["normal"][lab == g] - m).max() < 1e-6
            for i in np.flatnonzero(lab == g):                                       # part of the panel on [a, b]; the beam's edge falls inside a panel: that one is spread over the whole panel
                s = np.sort([(P["p0"][i] - a) @ d, (P["p1"][i] - a) @ d]); on = max(min(s[1], 1) - max(s[0], 0), 0) / (s[1] - s[0])
                if on > 0: src.append((i, on * inflow_per_length(x, m) * P["length"][i], sqrt(2 * K_B * x["T"] / M_D2), x["V"]))
    absorb = complete_absorbance(P, None, .3); zeta = panel_zeta(P, .3, absorb); v0 = sqrt(2 * K_B * 300 / M_D2); r = dvm.solve(GEO, .04, {g: [x for x, *_ in v] for g, v in sources(P, Kn).items()}, rate=0, D=16)
    Wt = np.average(r["n"], weights=r["mesh"].area) * w.sum() / NP; dt = DT * .7 * h / v0 * min(1, 2 * Kn); skip = steps // 4; nb = 20; lg = np.linspace(np.log(20.), np.log(6e5), 500)
    so = tempfile.mktemp(suffix=".so"); subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-shared", "-fPIC", str(W / "docs/research/reference_checks/audit_dsmc.c"), "-o", so, "-lm"], check=True); lib = ctypes.CDLL(so); lib.run.restype = ctypes.c_long
    pc = np.empty(mesh.B, np.int32); k, i = np.nonzero(mesh.nb < 0); pc[-1 - mesh.nb[k, i]] = k; ab, en, mom, info = np.zeros((nb, mesh.B)), np.zeros(mesh.B), np.zeros((mesh.K, 5)), np.zeros(3)
    a = lambda x, t=float: np.ascontiguousarray(x, t); q = lambda x: x.ctypes.data_as(ctypes.c_void_p); l, c = ctypes.c_long, ctypes.c_double; t = time.time()
    A = [a(mesh.xy), a(mesh.tri, np.int32), a(mesh.nb, np.int32), a(w), a(P["p0"]), a(P["p1"]), a(P["normal"]), pc, a(zeta), np.full(mesh.B, v0), a([s[0] for s in src], np.int32), a([s[1] for s in src]), a([s[2] for s in src]), a([s[3] for s in src])]; B = [q(x) for x in A]
    N = lib.run(l(seed), l(steps), l(skip), c(dt), c(Wt), l(mesh.K), *B[:4], l(mesh.B), *B[4:10], l(len(src)), *B[10:14], c(1.), c(1.), c(1.), c(1.), l(nb), q(ab), q(en), q(mom), q(info), l(int(4 * NP)), l(len(lg)), c(lg[0]), c(lg[1] - lg[0]), q(a(speed_rate(np.exp(lg)))))
    if N < 0: sys.exit("too many molecules")
    x = np.stack([ab[:, lab == o].sum(1) for o in ("pump", "gate1", "gate2")], 1); span = (steps - skip) * dt; n = mom[:, 0] * Wt / w / (steps - skip); u2 = (mom[:, 1]**2 + mom[:, 2]**2) / mom[:, 0]**2
    np.savez(out, f=x.sum(0) / x.sum(), n=n, T=M_D2 / (3 * K_B) * (mom[:, 3] / mom[:, 0] - u2), up=[en[lab == g].sum() * .5 * M_D2 * Wt / span for g in BEAMS], w=w, xy=mesh.xy, tri=mesh.tri, flux=sum(s[1] for s in src))
    print(out, "Kn", Kn, "fractions", (x.sum(0) / x.sum()).round(5), "out/in %.4f, %.0f per cell, %.0f s" % (x.sum() * Wt / span / sum(s[1] for s in src), info[0] / mesh.K, time.time() - t), flush=True)


def reference(files):
    r = [np.load(f) for f in files]; x = np.array([[*a["f"], np.average(a["n"], weights=a["w"]), np.average(a["T"], weights=a["w"] * a["n"]), *a["up"]] for a in r]); return x.mean(0), x.std(0, ddof=1) / len(x)**.5 if len(x) > 1 else 0 * x[0]


if __name__ == "__main__":
    what, Kn, *arg = sys.argv[1:]; Kn = float(Kn); np.set_printoptions(linewidth=200, suppress=True, precision=2)
    if what == "sim": simulate(Kn, float(arg[0]), float(arg[1]), int(arg[2]), int(arg[3]), float(arg[4]), arg[5]); sys.exit()
    ref, e = reference(arg); print("Kn %g: %d simulations, pumped, gate 1, gate 2 %s; below in %% of the simulation: pumped, up gate 1, up gate 2, mean n, mean T, energy up gate 1, gate 2;  statistical error" % (Kn, len(arg), ref[:3].round(4)), 100 * e / ref, flush=True)
    P, nodes, tri, _ = build_mesh(GEO, .02); mesh = dvm.Mesh(nodes, tri, P, 48); src, rng, kw = sources(P, Kn), np.random.default_rng(1), dict(mesh=mesh, D=48, tol=1e-5); arr = {}
    for g, v in src.items():
        d = [draw([x], a, b, m, 200000, rng) for x, a, b, m in v]; arr[g] = {k: np.concatenate([x[k] for x in d]) for k in d[0]}
    whole = {g: [cold, {**beam, "n": beam["n"] * PART}] for g, ((cold, *_), (beam, *_)) in src.items()}                                                  # the same gas, but even along the gate, with its direction
    rest = {g: [v[0], {"n": v[1]["n"] * inflow_per_length(v[1], ends(P, g)[2]) / inflow_per_length({"n": v[1]["n"], "T": t, "V": np.zeros(3)}, ends(P, g)[2]), "T": t, "V": np.zeros(3)}] for g, v in whole.items()
            for E, w in [groups.energies(draw([v[1]], *ends(P, g), 200000, rng))] for t in [w @ E / w.sum() / 2]}                                                                                      # even, straight down (cosine), same flux and energy
    def show(name, f):
        t = time.time(); s = f(); print("  %-46s" % name, 100 * (numbers(s) / ref - 1), " %.0f s" % (time.time() - t), *([len(s["groups"]), "groups, gap %.0e, cut %.0e" % (np.nanmax(abs(s["group_balance"])), s["cut_off"].max())] if "groups" in s else []), flush=True)
    same = dict(kw, rate=self_rate); real = groups.divide
    show("standard, molecule by molecule", lambda: groups.solve(GEO, .02, whole, arriving=arr, **same)); show("  ratio 1.41", lambda: groups.solve(GEO, .02, whole, arriving=arr, ratio=2**.5, **same)); show("  measured viscosity in group 0", lambda: groups.solve(GEO, .02, whole, arriving=arr, **kw))
    for name in ("energy", "beam"):
        groups.divide = rule(name, None); show("  whole molecules by " + name, lambda: groups.solve(GEO, .02, whole, arriving=arr, **same)); groups.divide = real
    show("one gas (ES-BGK), molecule by molecule", lambda: dvm.solve(GEO, .02, whole, arriving=arr, rate=self_rate, prandtl=2 / 3, es=True, accelerate=True, T_max=2e4, **kw))
    show("no collisions, molecule by molecule", lambda: dvm.solve(GEO, .02, whole, arriving=arr, rate=0, T_max=2e4, **kw))
    show("standard, even along the gate, direction kept", lambda: groups.solve(GEO, .02, whole, **same)); show("standard, even, straight down", lambda: groups.solve(GEO, .02, rest, **same))
