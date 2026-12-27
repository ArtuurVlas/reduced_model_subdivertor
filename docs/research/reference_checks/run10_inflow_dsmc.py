"""The measured inflow of run10 (every molecule that EIRENE sends down through the gates) in our solver and in particle simulation with real pair collisions, everything else the same:
shape of run10 with its walls at 812 K, plate that pumps 5 %, D2 set free at the walls. Left out in both: the gaps beside the plate (closed here, walls) and what is set free behind it.
So this tests the collisions, not run10 itself. Cross section of collisions/gas.py in both (self_rate in the solver, as real_inflow_dsmc.py); eirene: BGK with the collision rate of EIRENE instead.
Usage (env.sh, GATE_MESH=.003): run10_inflow_dsmc.py <traced case> sim <molecules> <time step s> <time s> <seed> <strength factor> <file.npz>
                                run10_inflow_dsmc.py <traced case> solve <standard|S28|narrow|one|even|eirene> <strength factor> <file.npz> ..."""
import ctypes, os, subprocess, sys, tempfile, time
import numpy as np
case, what, *arg = sys.argv[1:]; sys.argv = [sys.argv[0], case, "real"]
from gate_inflow import W, flow, gas, geo, released, size
from real_inflow_dsmc import reference
from collisions import dvm, groups
from collisions.gas import rate_eirene, self_rate, speed_rate
from radiosity.constants import K_B, M_D2
from radiosity.mesh import build_mesh
from radiosity.solver import panel_zeta
GAPS, TW, ZETA = ("gate_gap1", "gate_gap2"), 812., .05; shut = {g: 0. for g in GAPS}


def simulate(NP, dt, span, seed, factor, out):
    P, nodes, tri, _ = build_mesh(geo, size); mesh = dvm.Mesh(nodes, tri, P, 4); lab, w, v0 = P["label"], mesh.area, np.sqrt(2 * K_B * TW / M_D2)
    at, xy, vel, strength = [], [], [], []
    for g, a in flow.items():                                       # every molecule on the panel where it crosses
        k = np.flatnonzero(lab == g); e = P["p1"][k] - P["p0"][k]; s = np.einsum("nkd,kd->nk", a["place"][:, None] - P["p0"][k], e) / (e**2).sum(1); far = np.abs(s - .5); j = far.argmin(1); r = np.arange(len(j))
        t = np.clip(s[r, j], 1e-6, 1 - 1e-6); into = np.einsum("nd,nd->n", a["velocity"][:, :2], P["normal"][k][j]) > 0; print(g, "off the gate %.1e of the length of a panel, wrong way %.1e of the flux" % (max(far.min(1).max() - .5, 0), a["strength"][~into].sum() / a["strength"].sum()))
        at.append(k[j][into]); xy.append((P["p0"][k][j] + t[:, None] * e[j])[into]); vel.append(a["velocity"][into]); strength.append(factor * a["strength"][into])
    at, xy, vel, strength = map(np.concatenate, (at, xy, vel, strength)); free = factor * released(P) * P["length"]; Q = np.flatnonzero(free > 0); total = strength.sum() + free.sum()
    n = 3.3e19 * factor; Wt = n * w.sum() / NP; steps = int(span / dt); skip = steps // 4; nb = 20; lg = np.linspace(np.log(20.), np.log(6e5), 500)
    c = open(W + "/docs/research/reference_checks/audit_dsmc.c").read()
    for old, new in (("const double *tab)", "const double *tab, long A, const int *apanel, const double *axy, const double *avel, const double *acum, double arate)"),
                     ("        for (long i = 0; i < N; i++) { P *z = a + i; double left", """        acarry += arate * dt / Wt; long ka = (long)acarry; acarry -= ka;
        for (; ka > 0; ka--) { if (N >= cap) return -1; double r = U(); long lo = 0, hi = A - 1; while (lo < hi) { long m = (lo + hi) / 2; if (acum[m] < r) lo = m + 1; else hi = m; }
            P *z = a + N++; z->x = axy[2 * lo]; z->y = axy[2 * lo + 1]; z->vx = avel[3 * lo]; z->vy = avel[3 * lo + 1]; z->vz = avel[3 * lo + 2]; z->c = pcell[apanel[lo]]; z->dead = 0; }
        for (long i = 0; i < N; i++) { P *z = a + i; double left"""), ("double pairs = 0,", "double acarry = 0, pairs = 0,")):
        assert c.count(old) == 1, old; c = c.replace(old, new)
    d = tempfile.mkdtemp(); open(d + "/x.c", "w").write(c); subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-shared", "-fPIC", d + "/x.c", "-o", d + "/x.so", "-lm"], check=True); lib = ctypes.CDLL(d + "/x.so"); lib.run.restype = ctypes.c_long
    pc = np.empty(mesh.B, np.int32); k, i = np.nonzero(mesh.nb < 0); pc[-1 - mesh.nb[k, i]] = k; ab, en, mom, info = np.zeros((nb, mesh.B)), np.zeros(mesh.B), np.zeros((mesh.K, 5)), np.zeros(3)
    f = lambda x, t=float: np.ascontiguousarray(x, t); q = lambda x: x.ctypes.data_as(ctypes.c_void_p); l, c = ctypes.c_long, ctypes.c_double; t0 = time.time()
    A = [f(mesh.xy), f(mesh.tri, np.int32), f(mesh.nb, np.int32), f(w), f(P["p0"]), f(P["p1"]), f(P["normal"]), pc, f(panel_zeta(P, ZETA, shut)), np.full(mesh.B, v0), f(Q, np.int32), f(free[Q]), np.full(len(Q), v0), np.zeros((len(Q), 3))]
    M = [f(at, np.int32), f(xy), f(vel), f(np.cumsum(strength) / strength.sum()), f(speed_rate(np.exp(lg)))]; B = [q(x) for x in A]
    N = lib.run(l(seed), l(steps), l(skip), c(dt), c(Wt), l(mesh.K), *B[:4], l(mesh.B), *B[4:10], l(len(Q)), *B[10:14], c(1.), c(1.), c(1.), c(1.), l(nb), q(ab), q(en), q(mom), q(info), l(int(4 * NP)), l(len(lg)), c(lg[0]), c(lg[1] - lg[0]), q(M[4]),
                l(len(at)), q(M[0]), q(M[1]), q(M[2]), q(M[3]), c(strength.sum()))
    if N < 0: sys.exit("too many molecules")
    x = np.stack([ab[:, lab == o].sum(1) for o in ("pump", "gate1", "gate2")], 1); on = (steps - skip) * dt; n = mom[:, 0] * Wt / w / (steps - skip); u2 = (mom[:, 1]**2 + mom[:, 2]**2) / mom[:, 0]**2
    np.savez(out, f=x.sum(0) / x.sum(), n=n, T=M_D2 / (3 * K_B) * (mom[:, 3] / mom[:, 0] - u2), up=[en[lab == g].sum() * .5 * M_D2 * Wt / on for g in flow], w=w, xy=mesh.xy, tri=mesh.tri, half=[x[:10].sum(0) / x[:10].sum(), x[10:].sum(0) / x[10:].sum()])
    print(out, "fractions", (x.sum(0) / x.sum()).round(5), "halves of the time", (x[:10].sum(0) / x[:10].sum()).round(4), (x[10:].sum(0) / x[10:].sum()).round(4), "out/in %.4f, set free at walls %.3f of all, n %.3g, %.0f per cell, %.0f s" % (x.sum() * Wt / on / total, free.sum() / total, np.average(n, weights=w), info[0] / mesh.K, time.time() - t0), flush=True)


def solve(name, factor, files):
    ref, e = reference(files); many = lambda v: [{**m, "n": m["n"] * factor} for m in v]; g = {**{k: many(v) for k, v in gas.items()}, **{k: {"n": 1e6, "T": TW} for k in GAPS}}; t0 = time.time()
    kw = dict(D=48, tol=1e-5, T_wall=TW, zeta_pump=ZETA, absorbance=shut, released=lambda P: factor * released(P), rate=self_rate, **({} if name == "even" else {"arriving": {k: {**a, "strength": factor * a["strength"]} for k, a in flow.items()}}))
    if name == "eirene": s = dvm.solve(geo, size, g, S=28, T_max=1.5e5, accelerate=True, **{**kw, "rate": rate_eirene})
    elif name == "one": s = dvm.solve(geo, size, g, S=28, T_max=1.5e5, prandtl=2 / 3, es=True, accelerate=True, **kw)
    else: s = groups.solve_within(geo, size, g, **kw) if name in ("standard", "even") else groups.solve_within(geo, size, g, S=28, **kw) if name == "S28" else groups.solve(geo, size, g, ratio=2**.5, **kw)
    A = s["mesh"].area; x = np.array([s["fractions"]["pumped"], s["fractions"]["gate1"], s["fractions"]["gate2"], np.average(s["n"], weights=A), np.average(s["T"], weights=A * s["n"]), *((s["gates"][k]["flux"] * s["gates"][k]["energy"]).sum() for k in flow)])
    np.set_printoptions(linewidth=200, suppress=True, precision=2); print("%-9s x %g: pumped, up gate 1, gate 2, mean n, mean T, energy up gate 1, gate 2: %s, in %% of the simulation" % (name, factor, 100 * (x / ref - 1)), "+-", 100 * e / ref, "| %s, %.0f s, groups %s, estimated error %.2g, sum %.5f" % (x[:3].round(5), time.time() - t0, len(s["groups"]) if "groups" in s else 1, s.get("group_error", np.nan), x[:3].sum()), flush=True)


if what == "sim": simulate(float(arg[0]), float(arg[1]), float(arg[2]), int(arg[3]), float(arg[4]), arg[5])
else: solve(arg[0], float(arg[1]), arg[2:])
