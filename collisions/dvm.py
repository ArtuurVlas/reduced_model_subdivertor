"""Second approach: discrete velocities on the triangle mesh, linear discontinuous Galerkin in space, upwind sweeps.

Same BGK equation, boundary conditions, speeds and scaled units as collisions/moc.py. The transport differs:
instead of following tracks, every direction and speed is swept cell by cell, with a linear profile per triangle that may jump
between triangles. Particles are conserved per cell. The collision rate is constant per triangle.
Solver: Newton with GMRES. At low Kn, start from a solution at higher Kn (start=).
"""
import ctypes
import hashlib
import os
import subprocess
import tempfile
import time
import warnings
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres

from collisions.moc import RATE_EIRENE, speed_quadrature
from collisions.synthetic import Accelerator
from radiosity.constants import K_B, M_D2
from radiosity.gatesource import complete_absorbance, gate_temperatures
from radiosity.mesh import build_mesh
from radiosity.solver import panel_zeta
from radiosity.walls import panel_temperatures

_SOURCE = Path(__file__).with_name("dgsweep.c")


def _library():
    cpu = next((x for x in open("/proc/cpuinfo") if x.startswith("model name")), "") if os.path.exists("/proc/cpuinfo") else ""
    out = Path(tempfile.gettempdir()) / f"dgsweep_{os.getuid()}_{hashlib.sha1(_SOURCE.read_bytes() + cpu.encode()).hexdigest()[:12]}.so"
    if not out.exists():
        tmp = out.with_suffix(f".{os.getpid()}.so")
        subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-fopenmp", "-shared", "-fPIC", str(_SOURCE), "-o", str(tmp), "-lm"], check=True)
        os.replace(tmp, out)
    return ctypes.CDLL(str(out))


_p = lambda a: a.ctypes.data_as(ctypes.c_void_p)
_L = ctypes.c_long


class Mesh:
    """Triangles, neighbours and sweep orders for 2 D directions over the full turn."""

    def __init__(self, nodes, triangles, panels, D):
        self.lib, self.panels = _library(), panels
        xy, tri = np.ascontiguousarray(nodes, float), np.array(triangles, np.int32)
        a, b, c = xy[tri[:, 0]], xy[tri[:, 1]], xy[tri[:, 2]]
        area = 0.5 * ((b - a)[:, 0] * (c - a)[:, 1] - (b - a)[:, 1] * (c - a)[:, 0])
        tri[area < 0] = tri[area < 0][:, [0, 2, 1]]
        self.xy, self.tri, self.area, self.K, self.B = xy, tri, np.abs(area), len(tri), len(panels["p0"])
        key = lambda p: (round(p[0], 9), round(p[1], 9))
        panel = {(key(p), key(q)): i for i, (p, q) in enumerate(zip(panels["p0"], panels["p1"]))}
        edge = {(int(t[i]), int(t[(i + 1) % 3])): k for k, t in enumerate(tri) for i in range(3)}
        self.nb = np.array([[edge[v, u] if (v, u) in edge else -1 - panel[key(xy[u]), key(xy[v])]
                             for u, v in ((int(t[i]), int(t[(i + 1) % 3])) for i in range(3))] for t in tri], np.int32)
        self.plate = self.through = None            # plates (radiosity/geometry.py): their panels lie on edges between two triangles
        if "through" in panels:
            self.plate = np.array([[panel.get((key(xy[int(t[i])]), key(xy[int(t[(i + 1) % 3])])), -1) if n >= 0 else -1 for i, n in enumerate(m)] for t, m in zip(tri, self.nb)], np.int32)
            own, n = np.asarray(panels["through"], float), int((panels["label"] == "plate back").sum())
            other = np.concatenate([np.zeros(self.B - 2 * n), own[self.B - n:], own[self.B - 2 * n:self.B - n]])
            self.through = np.ascontiguousarray(np.stack([other, own], 1))           # per panel: share that comes in from the other side, share that goes on to the other side
            if np.unique(self.plate[self.plate >= 0]).size != 2 * n:
                raise RuntimeError("the triangles do not follow the plates")
        phi = (np.arange(2 * D) + 0.5) * np.pi / D
        self.ND, self.ex, self.ey, self.w = 2 * D, np.cos(phi), np.sin(phi), 1 / D
        self.order = np.empty((2 * D, self.K), np.int32)
        if self.lib.order(_L(self.K), _L(2 * D), _p(xy), _p(tri), _p(self.nb), _p(self.ex), _p(self.ey), _p(self.order)):
            raise RuntimeError("no sweep order for a direction")

    def sweep(self, src, em, shape, sig, c, q, full=False, gin=None, gout=None, pr=1.0, ref=1.0, mix=None, other=None, stress=None, stressout=None, gain=None, aniso=None, load=None, ends=None):
        mom, arr, arrE = np.empty((self.K, 3, 6)), np.empty(self.B), np.empty(self.B)
        src, em = np.ascontiguousarray(src, float), np.ascontiguousarray(em, float)
        self.lib.dg_sweep(_L(self.K), _L(self.B), _L(self.ND), _L(len(c)), _p(self.xy), _p(self.tri), _p(self.nb), _p(self.order),
                          _p(self.ex), _p(self.ey), ctypes.c_double(self.w), _p(c), _p(q), _p(sig), _p(src), _p(em), _p(shape), _L(int(full)), ctypes.c_double(pr),
                          None if gin is None else _p(gin), None if gout is None else _p(gout), _p(mom), _p(arr), _p(arrE), ctypes.c_double(ref),
                          None if mix is None else _p(mix), None if other is None else _p(other),
                          None if stress is None else _p(stress), None if stressout is None else _p(stressout), None if gain is None else _p(gain), None if aniso is None else _p(aniso),
                          None if self.plate is None else _p(self.plate), None if self.plate is None else _p(self.through),
                          None if load is None else _p(load), None if ends is None else _p(ends))
        return mom, arr, arrE


def speeds(S, T_max=1.0):
    """Speed points, weights and ref for int c exp(-ref c^2) F dc that also resolve a gas at T_max (in units of the reference temperature).
    The solver keeps f exp(ref c^2), ref = 1 / T_max: exp(c^2) itself overflows for the fastest points of a very hot gas.
    Well above the reference temperature the points crowd towards low speeds, so that the cold gas is resolved too: moments up to c^4 of every
    Maxwellian in between within 3e-3 with 16 points and 4e-4 with 20, up to T_max = 100."""
    if T_max <= 8:
        c, w = speed_quadrature(S)
        return (c, w, 1.0) if T_max <= 1 else (c * np.sqrt(T_max), w * T_max, 1 / T_max)
    x, w = np.polynomial.legendre.leggauss(S)
    a = 1.4 + 0.58 * np.log(T_max)
    scale = 5.6 * np.sqrt(T_max) / np.sinh(a)
    c = scale * np.sinh(a * (x + 1) / 2)
    return c, w / 2 * scale * a * np.cosh(a * (x + 1) / 2) * c * np.exp(-c**2 / T_max), 1 / T_max


@lru_cache(256)
def speeds_needed(low, top, beams=(), goal=1e-4):
    """Smallest number of speeds (at least 8) with which speeds(S, top) gives density, momentum, energy and energy flux of what can occur right within goal:
    gas at rest at every temperature from low to top, and beams: (temperature, drift). In units of the reference temperature and its speed sqrt(2 k T / m)."""
    what = [(t, 0.0) for t in np.geomspace(low, top, 12)] + list(beams)
    for S in (*range(8, 24, 2), 24, 28, 32, 40):
        c, q, ref = speeds(S, top)
        worst = 0.0
        for t, U in what:
            x = np.linspace(max(U - 7 * t**0.5, 0), U + 7 * t**0.5, 2001)
            exact = (x**np.arange(1, 5)[:, None] * np.exp(-(x - U)**2 / t)).sum(1) * (x[1] - x[0])
            worst = max(worst, np.abs(c**np.arange(4)[:, None] @ (q * np.exp(ref * c**2 - (c - U)**2 / t)) / exact - 1).max())
        if worst < goal:
            return S
    warnings.warn(f"40 speeds describe the inflow only within {worst:.0e}: a cold, fast beam?")
    return S


def crossing(mesh, k, x, v, C, v0):
    """Molecules at the places x (N, 2) with velocities v (N, 3), speed in the plane C v0: number of the panel among k (panel numbers) that each crosses, the middle one of three neighbouring directions,
    the weights of those three (exact for 1, cos, sin of the angle), length x cosine per panel and direction, and which of these come in."""
    P = mesh.panels
    p0, e = P["p0"][k], P["p1"][k] - P["p0"][k]
    t = np.clip(((x[:, None] - p0) * e).sum(-1) / (e**2).sum(1), 0, 1)
    b = np.linalg.norm(p0 + t[..., None] * e - x[:, None], axis=2).argmin(1)
    into = -(np.stack([e[:, 1], -e[:, 0]], 1) @ np.stack([mesh.ex, mesh.ey]))
    if (v[:, 0] * e[b, 1] - v[:, 1] * e[b, 0] > 1e-3 * C * v0 * np.hypot(*e[b].T)).any():           # the printed directions have 5 digits
        raise ValueError("arriving: a molecule that does not come in through the gate")
    h, ND = 2 * np.pi / mesh.ND, mesh.ND
    normal = np.arctan2(e[:, 0], -e[:, 1])                              # direction straight in; the directions that come in lie within a quarter turn
    ok = into > 1e-9 * np.abs(into).max()
    phi = np.arctan2(v[:, 1], v[:, 0])
    turn = lambda x: (x + np.pi) % (2 * np.pi) - np.pi
    near, d = np.rint(phi / h - 0.5).astype(int), np.full(len(x), -1)
    for step in (0, 1, -1, 2, -2):                                      # the middle one of three neighbours that all come in
        m = (near + step * np.where(turn(normal[b] - phi) > 0, 1, -1)) % ND
        good = (d < 0) & ok[b, m - 1] & ok[b, m] & ok[b, (m + 1) % ND]
        d[good] = m[good]
    if (d < 0).any():
        raise ValueError("arriving: more directions needed (D)")
    delta = turn(phi - (d + 0.5) * h)
    s = (1 - np.cos(delta)) / (1 - np.cos(h))
    return b, d, np.stack([s / 2 - np.sin(delta) / (2 * np.sin(h)), 1 - s, s / 2 + np.sin(delta) / (2 * np.sin(h))], 1), into, ok


def measured(mesh, k, a, c, q, n0, v0):
    """Distribution on the panels k of a gate from single molecules: a = {"place" (N, 2) [m], "velocity" (N, 3) [m/s], "strength" (N) [1/(m s)]}, only what comes in.
    Every molecule goes to the panel it crosses and there to the 3 nearest directions and 3 nearest speeds, with the weights that keep flux, momentum (vector) and energy exactly:
    interpolation exact for 1, cos, sin of the angle and 1, c, c^2 of the speed in the plane. The weights can be negative (down to about -1/8; more for a molecule that comes in nearly along the gate)."""
    k = np.flatnonzero(k)
    x, v, w = (np.asarray(a[i], float) for i in ("place", "velocity", "strength"))
    C = np.hypot(v[:, 0], v[:, 1]) / v0
    if C.max() > 1.05 * c[-1]:
        raise ValueError(f"arriving: a molecule of {C.max() * v0:.0f} m/s in the plane, faster than all speeds of the solver ({c[-1] * v0:.0f}); take a larger T_max")
    b, d, wd, into, ok = crossing(mesh, k, x, v, C, v0)
    ND = mesh.ND
    j = np.clip(np.searchsorted((c[1:] + c[:-1]) / 2, C), 1, len(c) - 2)
    c3 = c[j[:, None] + [-1, 0, 1]]
    wc = np.stack([(C - c3[:, m]) * (C - c3[:, n]) / ((c3[:, i] - c3[:, m]) * (c3[:, i] - c3[:, n])) for i, m, n in ((0, 1, 2), (1, 0, 2), (2, 0, 1))], 1)
    out = np.zeros((len(k), ND, len(c), 2))
    for i in range(3):
        for m in range(3):
            y = w * wd[:, i] * wc[:, m] / (n0 * v0)
            np.add.at(out, (b, (d + i - 1) % ND, j + m - 1), np.stack([y, y * (v[:, 2] / v0)**2], 1))
    return out / np.where(ok, mesh.w * into, 1.0)[:, :, None, None] / (q * c)[:, None]


def incoming(mesh, gas, c, ref, n0, T0, arriving=None, q=None):
    """Density [n0] and distribution (panels, directions, speeds, 2), as the sweeps want it, of the gas that comes in through the gates. arriving: gates whose gas is given molecule by molecule (measured)."""
    label, v0 = mesh.panels["label"], np.sqrt(2 * K_B * T0 / M_D2)
    n_in, gin = np.zeros(mesh.B), np.zeros((mesh.B, mesh.ND, len(c), 2))
    for g, v in gas.items():
        n_in[label == g] = sum(x["n"] for x in v) / n0
        for x in v:
            t, U = x["T"] / T0, np.asarray(x.get("V", (0, 0, 0)), float) / v0
            along = (mesh.ex * U[0] + mesh.ey * U[1])[:, None]
            f = x["n"] / n0 / t * np.exp(ref * c**2 - ((c - along)**2 + U[0]**2 + U[1]**2 - along**2) / t)
            gin[label == g] += np.stack([f, (t / 2 + U[2]**2) * f], -1)
    for g, a in (arriving or {}).items():
        # the groups ask for the same again in every round: remembered with the mesh, by content
        parts = [np.ascontiguousarray(x, float) for x in (a["place"], a["velocity"], a["strength"], c, q, (n0, v0))]
        key = (g, *(x.shape for x in parts), hashlib.blake2b(b"".join(x.tobytes() for x in parts)).digest())
        known = mesh.__dict__.setdefault("known_inflow", {})
        if key not in known:
            while len(known) >= 64:
                del known[next(iter(known))]
            known[key] = measured(mesh, label == g, a, c, q, n0, v0)
        gin[label == g] = known[key]
    return n_in, gin


def limited(m):
    """Moments (K, 3, 6) at the corners of every triangle, drawn towards the average of the triangle as far as needed to keep density and
    temperature positive at the corners: the linear scaling limiter of Zhang & Shu, J. Comput. Phys. 229 (2010) 8918. The averages do not change;
    triangles without a problem are untouched; one whose average itself makes no sense (no gas gets there) counts as empty. Needed next to a vacuum, where a linear profile undershoots."""
    n, T = m[..., 0], lambda x: 1 + (x[..., 3] - 2 / 3 * (x[..., 1:3]**2).sum(-1) / x[..., 0]) / x[..., 0]
    with np.errstate(all="ignore"):
        bad = np.flatnonzero(~((n > 0) & (T(m) > 0)).all(1))
        if not len(bad):
            return m
        b, a = m[bad], m[bad].mean(1, keepdims=True)
        empty = ~((a[..., 0] > 1e-12 * np.abs(m[..., 0]).max()) & (T(a) > 0))[:, 0]
        a[empty] = 0.0
        a[empty, 0, 0] = 1e-12 * np.abs(m[..., 0]).max()
        b[empty] = a[empty]
        good = lambda x: ((x[..., 0] > 0.01 * a[..., 0]) & (T(x) > 0.01 * T(a))).all(1)
        lo, hi = np.zeros(len(bad)), np.ones(len(bad))
        for _ in range(30):
            mid = (lo + hi) / 2
            ok = good(a + mid[:, None, None] * (b - a))
            lo, hi = np.where(ok, mid, lo), np.where(ok, hi, mid)
    m = m.copy()
    m[bad] = a + lo[:, None, None] * (b - a)
    return m


def refuse_empty(mesh, gates, free=0.0):
    """ValueError if a plate closes off a part of the gas that nothing gets into: with collisions there is no density and temperature to compute there.
    gates: label -> what comes in; free (B): set free per panel."""
    if mesh.plate is None:
        return
    source = np.isin(mesh.panels["label"], [g for g, v in gates.items() if sum(x["n"] for x in ([v] if isinstance(v, dict) else v)) > 0]) | (np.asarray(free) > 0)
    side = np.where(mesh.nb < 0, -1 - mesh.nb, mesh.plate)
    seen = ((side >= 0) & source[side]).any(1)
    onward = (mesh.nb >= 0) & ((mesh.plate < 0) | (mesh.through[mesh.plate, 1] > 0))
    new = seen
    while new.any():
        reached = np.zeros(mesh.K, bool)
        reached[mesh.nb[new][onward[new]]] = True
        new = reached & ~seen
        seen = seen | new
    if not seen.all():
        at = mesh.xy[mesh.tri[~seen]].mean((0, 1))
        raise ValueError(f"no gas gets to {mesh.area[~seen].sum():.3g} m^2 around ({at[0]:.3f}, {at[1]:.3f}) m: a plate with through = 0 closes it off and nothing comes in there. "
                         "With collisions that has no solution: give the plate a through above 0 or a gap, or leave that part out of the geometry")


def solve(geometry, mesh_size, gates, *, rate=RATE_EIRENE, zeta_pump=0.3, absorbance=None, D=24, S=None, tol=1e-6, outer=30,
          mesh=None, start=None, accelerate=False, T_max=None, prandtl=1.0, T_wall=300.0, T_reflect=None, released=None, partner=None, es=False, arriving=None, imposed=None, _thinner=0):
    """Fields are averages per triangle; "stress": int v_x^2, v_x v_y, v_y^2 of the distribution [m^-3 (m/s)^2].
    T_wall [K]: walls and pump, one value or segment -> T. T_reflect: gate -> T [K] of what a partly absorbing gate sends back
    (default: the temperature of its inflow). Both as in radiosity.solver.run_model.
    released: gas set free at the surfaces besides the inflow, per panel [1/(m^2 s)] (array, or function of the panels), diffuse at the
    temperature of the surface: molecules that another code followed to the wall, or atoms that recombined there. Counts as inflow.
    gates: label -> {"n", "T", optional "V": drift (x, y, z) [m/s]} or a list of such Maxwellians. The energy of a drift out of the
    plane is kept, its momentum is not. T_max [K] sets the speed points (default from the gates).
    rate: collisions per time and density [m^3/s], a number (default: EIRENE's) or a function of T [K] (collisions.gas.rate_d2: real D2).
    S: number of speeds; default: as many as the temperatures and drifts ask for (speeds_needed). D: directions over half a turn; 24 is within 0.07 % of 96, above Kn 10 compare once with 48.
    prandtl: 1 = BGK, 2/3 = Shakhov model (right heat conduction at the same viscosity).
    es: with prandtl 2/3, the ES-BGK model (Holway 1966) instead of Shakhov: same viscosity and heat conduction, never a negative distribution.
    partner: collisions with another gas (collisions/hot.py): (rate per molecule [1/s], velocity (K, 2) [m/s], temperature [K]) per triangle of mesh;
    each takes a molecule out and puts it back in the Maxwellian with that velocity and temperature. With a fourth array, the molecules set free per second and
    volume [1/(m^3 s)] in that Maxwellian, instead of as many as were taken out, and a fifth (K, 5): their temperature tensor xx, xy, yy [K]
    and mean of C C^2 [(m/s)^3], C relative to the flow (collisions/groups.py). A sixth: the share of the molecules taken out that comes back, on top of the fourth;
    it follows the density of this solution, so that a change of the density does not have to wait for the next round.
    imposed: for tests with a chosen solution (collisions/manufactured.py): function of (mesh, c, ref, n0, T0, rate) that returns an extra source and extra incoming gas, load and ends as
    in dgsweep.c (each may be None), and a mask (B,) of the panels that send nothing back themselves: there ends is all that comes in. The balance is then not checked.
    Result "leaving": molecules that leave for good, "imposed": what load brings, both [1/(m s)]; "gates": per gate the returning molecules by panel, direction and speed:
    flux [1/(m s)] that leaves through the gate, angle [rad] in the plane, in-plane speed [m/s], energy [J] per molecule.
    arriving: gate -> the gas that comes in molecule by molecule instead of as Maxwellians, with its measured place, direction and speed (see measured). Its flux, momentum and
    energy count; the Maxwellians of that gate in gates then only choose the speeds and give the temperature of what a partly absorbing gate sends back.
    tol: relative error of the moments (without accelerate: their change in one flight). accelerate: fluid preconditioner (collisions/synthetic.py), used where the gas is dense enough for it."""
    t0 = time.perf_counter()
    if mesh is None:
        panels, nodes, triangles, _ = build_mesh(geometry, mesh_size)
        mesh = Mesh(nodes, triangles, panels, D)
    gas = {g: [dict(v)] if isinstance(v, dict) else [dict(x) for x in v] for g, v in gates.items()}
    P, K, B, label = mesh.panels, mesh.K, mesh.B, mesh.panels["label"]
    t1 = time.perf_counter()
    absorb = complete_absorbance(P, absorbance, zeta_pump)
    rest = {g: [{**x, "V": np.asarray(x.get("V", (0, 0, 0)), float)} for x in v] for g, v in gas.items()}
    T_panel = panel_temperatures(P, T_wall, gate_temperatures(P, rest, absorb, T_reflect))[1]
    emits = np.isfinite(T_panel)                            # a fully absorbing gate sends nothing back
    T0 = np.average(T_panel[emits], weights=P["length"][emits])          # reference temperature
    v0 = np.sqrt(2 * K_B * T0 / M_D2)
    free = np.zeros(B) if released is None else np.asarray(released(P) if callable(released) else released, float)
    n0 = max([sum(x["n"] for x in v) for v in gas.values()] + [2 * np.sqrt(np.pi) * free.max() / v0])
    hot = max([0.0, *(x["T"] + M_D2 * np.dot(x.get("V", (0, 0, 0)), x.get("V", (0, 0, 0))) / (3 * K_B) for v in gas.values() for x in v)])
    top = (max(hot, T_panel[emits].max()) if T_max is None else T_max) / T0
    if not S:
        gases = [(round(x["T"] / T0, 2), round(float(np.sqrt((x["V"]**2).sum()) / v0), 2)) for v in rest.values() for x in v]
        S = speeds_needed(round(min([T_panel[emits].min() / T0] + [t for t, _ in gases]), 2), round(top, 1 if top > 8 else 2), tuple(g for g in gases if g[1] > 0.05 and g[0] + 2 / 3 * g[1]**2 < 1.01 * top))
    c, q, ref = speeds(S, top)
    t = np.where(emits, T_panel / T0, 1.0)[:, None]
    shape, unit = np.exp(c**2 * (ref - 1 / t)), (q * c * np.exp(c**2 * (ref - 1))).sum()
    shape *= unit / (shape @ (q * c))[:, None]     # the same flux at every temperature, exactly
    shape = np.stack([shape, t / 2 * shape], -1)
    zeta = panel_zeta(P, zeta_pump, absorb)
    load, ends, given = (None, None, None) if imposed is None else imposed(mesh, c, ref, n0, T0, rate)
    if given is not None:
        zeta = np.where(given, 1.0, zeta)
    n_in, gin = incoming(mesh, gas, c, ref, n0, T0, arriving, q)
    # emitted flux of density 1 with these directions, per panel: exact conservation
    N = np.stack([P["p1"][:, 1] - P["p0"][:, 1], P["p0"][:, 0] - P["p1"][:, 0]], 1)
    into = -(N @ np.stack([mesh.ex, mesh.ey]))
    unit = mesh.w * np.clip(into, 0, None).sum(1) * unit
    refl, M = (1 - zeta) / unit, 18 * K
    es = es and prandtl != 1
    E = M + 9 * K * es                                      # x: moments, for ES-BGK second moments, re-emission
    free = free * P["length"] / (n0 * v0)
    if (free[unit * emits == 0] > 0).any():
        raise ValueError("released: a fully absorbing gate has no temperature to release gas at; give it as inflow")
    inflow = mesh.w * np.einsum("bd,bds,s->b", np.clip(into, 0, None), gin[..., 0], q * c) + free
    if ends is not None:
        inflow = inflow + mesh.w * np.einsum("bd,bdes,s->b", np.clip(into, 0, None), ends[:, :, :, 0], q * c) / 2
    free = free / unit
    sweeps = [0]
    if partner is not None:
        out_rate = np.ascontiguousarray(partner[0], float) / v0
        other = np.column_stack([np.asarray(partner[1]) / v0, np.asarray(partner[2]) / T0]).astype(float).copy()
        made = np.asarray(partner[3], float) / (n0 * v0) if len(partner) > 3 else None
        aniso = np.ascontiguousarray(np.asarray(partner[4]) / [T0, T0, T0, v0**3, v0**3]) if len(partner) > 4 else None
        again = np.asarray(partner[5], float) if len(partner) > 5 else 0.0

    second = np.empty((K, 3, 3))                            # int c_x^2, c_x c_y, c_y^2 of the last full flight, for the result

    def once(x, gin, sig, full, gout=None):
        sweeps[0] += 1
        src = x[:M].reshape(K, 3, 6)
        flight = prandtl * sig if es else sig                 # ES-BGK has fewer but stronger collisions
        more = dict(stressout=second) if gout is not None else {}
        if es:
            both = np.concatenate([src, x[M:E].reshape(K, 3, 3)], 2)
            both = limited(both) if full else both
            src, more = both[..., :6], dict(stress=both[..., 6:].copy() if full else None, stressout=np.empty((K, 3, 3)))
        pair = {} if partner is None or not full else dict(mix=out_rate / (flight + out_rate + 1e-300), other=other, gain=None if made is None else np.ascontiguousarray((made + again * out_rate * np.maximum(mean(x)[:, 0], 0)) / (flight + out_rate + 1e-300)), aniso=aniso)
        if gin is not None and imposed is not None:
            more.update(load=load, ends=ends)
        mom, arr, _ = mesh.sweep(limited(src) if full and not es else src, x[E:], shape, flight + out_rate if pair else flight, c, q, full, gin, gout, prandtl, ref, **pair, **more)
        if es:
            second[:] = more["stressout"]
        if prandtl == 1 and gout is None:
            mom[..., 4:] = 0            # BGK does not use the heat flux
        return np.concatenate([mom.ravel(), *([more["stressout"].ravel()] if es else []), refl * arr + (0 if gin is None else free)]), arr

    cold = start is None
    collide = callable(rate) or rate > 0
    if collide and partner is None:
        refuse_empty(mesh, gas, free)
    if cold and collide:
        # the collisionless solution has the right temperatures and flow to begin with
        start = solve(geometry, mesh_size, gates, rate=0, zeta_pump=zeta_pump, absorbance=absorbance, D=D, S=S, tol=1e-4, mesh=mesh, T_max=T_max, prandtl=prandtl, T_wall=T_wall, T_reflect=T_reflect, released=released, es=es, arriving=arriving, imposed=imposed)
        sweeps[0] += start["sweeps"]
    x = np.concatenate([np.tile([n_in.max() or 1.0, 0, 0, 0, 0, 0], 3 * K), *([np.tile([n_in.max() / 2 or 0.5, 0, n_in.max() / 2 or 0.5], 3 * K)] if es else []), np.zeros(B)]) if start is None else start["x"].copy()
    its = []
    mean = lambda x: x[:M].reshape(K, 3, 6).mean(1)

    def nu(x):
        """Collision rate / v0 per cell [1/m]."""
        m = mean(x)
        n = np.maximum(m[:, 0], 1e-12)
        T = T0 * np.maximum(1 + m[:, 3] / n - 2 / 3 * ((m[:, 1:3] / n[:, None])**2).sum(1), 0.05) if callable(rate) else None
        return (rate(T) if callable(rate) else rate) * n0 / v0 * np.maximum(m[:, 0], 0)

    def physical(x):
        m = mean(x)
        return (m[:, 0] > 0).all() and (1 + m[:, 3] / m[:, 0] - 2 / 3 * ((m[:, 1:3] / m[:, :1])**2).sum(1) > 0).all()

    # Jacobian-free Newton-Krylov: GMRES on finite differences of the full residual, rate and Maxwellian included
    residual = lambda x: once(x, gin, nu(x), collide)[0] - x
    # In thin gas the fluid equations have nothing to say: plain GMRES is 4-9 times faster there, and they fail at very low density. So only when the
    # free path is shorter than half the size of the room (4 area / circumference).
    path = 1 / max(np.average(nu(x), weights=mesh.area), 1e-300) if collide else np.inf
    accelerate = accelerate and path < 2 * mesh.area.sum() / P["length"].sum()
    fluid = Accelerator(mesh, zeta, prandtl) if accelerate else None
    if fluid and es:                    # the fluid equations correct moments and re-emission; second moments as they are
        def precondition(z):
            y = fluid(np.concatenate([z[:M], z[E:]]))
            return np.concatenate([y[:M], z[M:E], y[M:]])
    else:
        precondition = fluid

    def error(x, r):
        """Error of x relative to x. In dense gas the residual (the change in one flight) is far smaller than the error, so with
        the accelerator its estimate of the error is used."""
        if fluid:
            fluid.update(nu(x), mean(x))
        return np.linalg.norm(precondition(r) if fluid else r) / np.linalg.norm(x)

    r = residual(x)
    history = [error(x, r)]
    while len(its) < outer and history[-1] > tol:
        count, size = [0], np.linalg.norm(x)

        def jacobian(z):
            if not collide:
                return z - once(z, None, np.zeros(K), False)[0]
            e = 1e-6 * size / max(np.linalg.norm(z), 1e-300)
            return (r - residual(x + e * z)) / e

        # right preconditioning: GMRES keeps watching the true residual; solve no further than Newton can use, nor than the tolerance asks
        dx, _info = gmres(LinearOperator((len(x),) * 2, matvec=(lambda z: jacobian(precondition(z))) if fluid else jacobian, dtype=float), r, rtol=1e-2,
                          atol=0.3 * tol / history[-1] * np.linalg.norm(r),
                          restart=100, maxiter=2, callback=lambda _: count.__setitem__(0, count[0] + 1), callback_type="pr_norm")
        if fluid:
            dx = precondition(dx)
        its.append(count[0])
        step, size_r = 1.0, np.linalg.norm(precondition(r) if fluid else r)
        while step > (0.1 if cold else 1e-3):        # a cold start that needs small steps is better served by the detour below
            y = x + step * dx
            if not collide or physical(y):        # without collisions the equations are linear: a small undershoot in a near-vacuum does no harm
                r_new = residual(y)
                # in dense gas the residual says little about the error: compare the estimated errors, same estimator for both
                if np.linalg.norm(precondition(r_new) if fluid else r_new) < (1 - step / 4) * size_r:
                    break
            step /= 2
        else:
            if not cold:
                raise RuntimeError(f"Newton step fails at residual {history[-1]:.1e}; start from a solution at higher Kn")
            if _thinner == 6:
                raise RuntimeError("no start found, also not at 1/4000 of the density: is part of the domain (nearly) empty?")
            # cold start too far off: first a rough solution at a quarter of the density
            thin = solve(geometry, mesh_size, {g: [{**x, "n": x["n"] / 4} for x in v] for g, v in gas.items()}, rate=rate, zeta_pump=zeta_pump,
                         absorbance=absorbance, D=D, S=S, tol=1e-3, outer=outer, mesh=mesh, accelerate=accelerate, T_max=T_max, prandtl=prandtl, T_wall=T_wall, T_reflect=T_reflect, released=None if released is None else lambda P: np.asarray(released(P) if callable(released) else released, float) / 4, partner=partner, es=es, arriving={g: {**a, "strength": np.asarray(a["strength"], float) / 4} for g, a in (arriving or {}).items()}, imposed=imposed, _thinner=_thinner + 1)
            s = solve(geometry, mesh_size, gates, rate=rate, zeta_pump=zeta_pump, absorbance=absorbance, D=D, S=S, tol=tol,
                      outer=outer, mesh=mesh, start=thin, accelerate=accelerate, T_max=T_max, prandtl=prandtl, T_wall=T_wall, T_reflect=T_reflect, released=released, partner=partner, es=es, arriving=arriving, imposed=imposed)
            return {**s, "sweeps": s["sweeps"] + thin["sweeps"] + sweeps[0], "time_mesh": t1 - t0, "time_solve": time.perf_counter() - t1}
        x, r = y, r_new
        history.append(error(x, r))
    gout = np.zeros_like(gin)
    y, arr = once(x, gin, nu(x), collide, gout)
    m = mean(y)
    u = m[:, 1:3] / m[:, :1]
    out = zeta * arr / inflow.sum()
    frac = {"pumped": out[label == "pump"].sum(), **{g: out[label == g].sum() for g in gates}}
    open_system = imposed is not None or partner is not None and len(partner) > 3        # molecules come from and go to other groups: the balance is theirs to check
    if (abs(sum(frac.values()) - 1) > 1e-3 and not open_system or history[-1] > tol) and tol < 1e-4:        # not for rough starting solutions
        warnings.warn(f"not converged: fractions add up to {sum(frac.values()):.4f}, error {history[-1]:.1e}; "
                      + ("take a smaller tol, or more speeds (S)" if accelerate else "use accelerate=True"))
    # flux of returning molecules [1/(m s)] by panel, direction and speed, and their energy [J] in the plane + mean out of it
    ret = {}
    for g in gas:
        k = label == g
        flux = mesh.w * np.clip(-into[k], 0, None)[:, :, None] * gout[k][..., 0] * (q * c) * zeta[k][:, None, None] * n0 * v0
        ez = np.divide(gout[k][..., 1], gout[k][..., 0], out=np.zeros_like(flux), where=gout[k][..., 0] != 0)         # also where f undershoots: sums of flux x energy are exact
        ret[g] = {"panels": np.flatnonzero(k), "angle": np.arctan2(mesh.ey, mesh.ex), "speed": c * v0, "flux": flux,
                  "energy": 0.5 * M_D2 * v0**2 * (c**2 + ez)}
    return {"n": m[:, 0] * n0, "u": u * v0, "T": T0 * (1 + m[:, 3] / m[:, 0] - 2 / 3 * (u**2).sum(1)), "q": m[:, 4:] / 2 * n0 * M_D2 * v0**3, "stress": second.mean(1) * n0 * v0**2,
            "fractions": frac, "gates": ret, "inflow": inflow.sum() * n0 * v0,
            "leaving": (zeta * arr).sum() * n0 * v0, "imposed": 0.0 if load is None else mesh.w * np.einsum("dkis,s->", load[:, :, :, 0], q * c) * n0 * v0,
            "balance": sum(frac.values()), "mesh": mesh, "x": x, "sweeps": sweeps[0], "gmres": its, "history": history,
            "time_mesh": t1 - t0, "time_solve": time.perf_counter() - t1}
