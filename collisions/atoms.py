"""D atoms next to the D2 below the gates (design: docs/research/2026-12-26-atoms-design.md).

D comes in through the gates. At a wall it is reflected as D or sticks and comes back as half a D2 at the wall temperature. In the gas D collides with D2 and with D.
  D    full velocities (direction in the plane, speed, angle to the plane), same mesh and same linear upwind sweep as dvm.py (atomsweep.c), Newton-GMRES;
  D2   dvm.solve with released= (D2 made at the walls) and partner= (collisions with D).
The two are solved in turn. Collisions between them: one Maxwellian per pair of gases, Bobylev, Bisi, Groppi, Spiga, Potapenko, Kinet. Relat. Models 11 (2018) 1377
(equations 9-16 of arXiv 2505.19735), with as many collisions as give the viscosity of the mixture (Pair). EIRENE's collisions have the same form (modbgk.f), with rates of their own.
Nothing is fitted. Densities [1/m^3], temperatures [K], velocities [m/s]; per metre depth where the plane is meant.
"""
import ctypes
import hashlib
import os
import subprocess
import tempfile
import time
import warnings
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres

from collisions import dvm, model
from radiosity.constants import K_B, M_D2
from radiosity.gatesource import complete_absorbance, gate_temperatures
from radiosity.mesh import build_mesh
from radiosity.solver import panel_zeta
from radiosity.walls import panel_temperatures

M_D = M_D2 / 2
EV = 1.602176634e-19
_SOURCE = Path(__file__).with_name("atomsweep.c")
_p, _L = dvm._p, dvm._L


def _library():
    cpu = next((x for x in open("/proc/cpuinfo") if x.startswith("model name")), "") if os.path.exists("/proc/cpuinfo") else ""
    out = Path(tempfile.gettempdir()) / f"atomsweep_{os.getuid()}_{hashlib.sha1(_SOURCE.read_bytes() + cpu.encode()).hexdigest()[:12]}.so"
    if not out.exists():
        tmp = out.with_suffix(f".{os.getpid()}.so")
        subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-fopenmp", "-shared", "-fPIC", str(_SOURCE), "-o", str(tmp), "-lm"], check=True)
        os.replace(tmp, out)
    return ctypes.CDLL(str(out))


# ---------------------------------------------------------------- walls
class Reflection:
    """What a wall does with an atom: rows(E, cos) gives for every energy of arrival [eV] and cosine to the normal the chance of reflection, and energy(E, cos, u) the energy
    that a share u of the reflected atoms stays below. fixed: (chance, share of the energy kept), as RINTEG and EINTEG in EIRENE. table: a TRIM file of EIRENE.
    Nothing is reflected at or below lowest [eV] (ERMIN in EIRENE). Reflected atoms leave with a cosine law (EIRENE takes the direction from the table too)."""

    def __init__(self, fixed=None, table=None, lowest=0.1):
        self.fixed, self.lowest, self.cos = fixed, lowest, np.ones(1)
        if table is not None:
            self.E, self.angle, self.chance, self.quantile = read_trim(table)
            self.cos = np.linspace(0, 1, 21)

    def rows(self, E, cos):
        if self.fixed is not None:
            return np.full(np.broadcast(E, cos).shape, float(self.fixed[0]))
        return np.clip(self._table(self.chance[..., None], E, cos)[..., 0], 0, 1)

    def energy(self, E, cos, u):
        """(..., len(u)) [eV], not above E."""
        if self.fixed is not None:
            return np.multiply.outer(self.fixed[1] * np.broadcast_arrays(E, cos)[0], np.ones(len(u)))
        share = self._table(self.quantile, E, cos)                      # at the shares 0.1, 0.3, 0.5, 0.7, 0.9; straight lines, going on at the ends
        i = np.clip(((u - 0.1) / 0.2).astype(int), 0, 3)
        f = (u - 0.1) / 0.2 - i
        return np.clip((1 - f) * share[..., i] + f * share[..., i + 1], 1e-3, 1) * np.asarray(np.broadcast_arrays(E, cos)[0])[..., None]

    def _table(self, y, E, cos):
        """Linear in energy and angle as in EIRENE, also below the first energy."""
        E, a = np.broadcast_arrays(np.minimum(E, self.E[-1]), np.degrees(np.arccos(np.clip(cos, 0, 1))))
        i, j = np.clip(np.searchsorted(self.E, E) - 1, 0, len(self.E) - 2), np.clip(np.searchsorted(self.angle, a) - 1, 0, len(self.angle) - 2)
        f = ((E - self.E[i]) / (self.E[i + 1] - self.E[i]))[..., None]
        g = np.clip((a - self.angle[j]) / (self.angle[j + 1] - self.angle[j]), 0, 1)[..., None]
        return (1 - f) * ((1 - g) * y[i, j] + g * y[i, j + 1]) + f * ((1 - g) * y[i + 1, j] + g * y[i + 1, j + 1])


def read_trim(path):
    """Energies [eV], angles of arrival [degrees], chance (energies, angles) and energy kept at the shares 0.1 ... 0.9 (energies, angles, 5), from a file of
    Eirene/Database/Surfacedata/TRIM. The energies in the file are shares of the energy of arrival."""
    lines = Path(path).read_text(errors="replace").splitlines()[4:]
    numbers, blocks, k = [], [], 0
    for line in lines:
        try:
            numbers.append([float(x) for x in line.split()])
        except ValueError:
            numbers.append([])
    while k < len(numbers):
        if len(numbers[k]) >= 7:
            rest = [x for x in numbers[k + 1:k + 40] if len(x) == 5]
            blocks.append((numbers[k][4], numbers[k][5], numbers[k][6], rest[0]))
            k += 30
        k += 1
    E, angle = np.array(sorted({b[0] for b in blocks})), np.array(sorted({b[1] for b in blocks}))
    if len(blocks) != len(E) * len(angle):
        raise ValueError(f"{path}: {len(blocks)} blocks for {len(E)} energies and {len(angle)} angles")
    chance, quantile = np.empty((len(E), len(angle))), np.empty((len(E), len(angle), 5))
    for e, a, r, z in blocks:
        i, j = np.searchsorted(E, e), np.searchsorted(angle, a)
        chance[i, j], quantile[i, j] = r, z
    return E, angle, chance, quantile


# ---------------------------------------------------------------- one gas with full velocities
def angles_to_plane(P):
    """x = speed in the plane / speed, and weights for int sin(a) da over the angle a to the z axis, 0 to pi: Gauss points for all powers of x, even and odd, up to 2 P - 1."""
    t, w = np.polynomial.legendre.leggauss(400)
    t, w = (t + 1) * np.pi / 4, w * np.pi / 4
    x, w = np.sin(t), w * np.sin(t)
    a, b, old, now = [], [], np.zeros_like(x), np.ones_like(x)              # Stieltjes: recurrence of the orthogonal polynomials
    for k in range(P):
        size = w @ now**2
        a.append(w @ (x * now**2) / size)
        b.append(size / last if k else size)
        old, now, last = now, (x - a[-1]) * now - (b[-1] if k else 0) * old, size
    v, vec = np.linalg.eigh(np.diag(a) + np.diag(np.sqrt(b[1:]), 1) + np.diag(np.sqrt(b[1:]), -1))
    return v, 2 * b[0] * vec[0]**2


def speeds(low, top, beams=(), goal=3e-5, widest=0.36):
    """Speeds V and weights for int V^2 F dV: even steps in log V, as wide as density, momentum, energy and energy flux of gases at rest from low to top and of beams
    (temperature, drift) allow within goal. Units of the reference temperature and its speed."""
    what = [(t, 0.0) for t in np.geomspace(low, top, 8)] + list(beams)
    first, last = np.log(0.1 * low**0.5), np.log(max(U + 5.2 * t**0.5 for t, U in what))
    for step in (x for x in (0.36, 0.32, 0.28, 0.24, 0.2, 0.17, 0.14, 0.12, 0.1) if x <= widest):
        x = np.linspace(first, last, int(np.ceil((last - first) / step)) + 1)
        h = x[1] - x[0]
        V, w = np.exp(x), h * np.exp(3 * x)
        w[0] /= 1 - np.exp(-3 * h)                                         # the speeds below the first point: F constant there
        worst = 0.0
        for t, U in what:
            y = np.linspace(max(U - 8 * t**0.5, 0), U + 8 * t**0.5, 4001)
            exact = (y**np.arange(2, 6)[:, None] * np.exp(-(y - U)**2 / t)).sum(1) * (y[1] - y[0])
            worst = max(worst, np.abs(V**np.arange(4)[:, None] @ (w * np.exp(-(V - U)**2 / t)) / exact - 1).max())
        if worst < goal:
            return V, w
    warnings.warn(f"the speeds describe the inflow only within {worst:.0e}: a cold, fast beam?")
    return V, w


class Gas:
    """One gas of molecules of this mass on a dvm.Mesh. gates: label -> list of {"n", "T", "V"}. zeta (B): share caught per panel. reflection: Reflection or None.
    thermal: temperature per panel [K] at which what is neither caught nor reflected comes back as the same gas; None: it sticks, and "stuck" tells where."""

    def __init__(self, mesh, gates, *, mass, zeta, T_low, T_top, reflection=None, thermal=None, P=4):
        self.mesh, self.mass, self.zeta, self.lib = mesh, mass, zeta, _library()
        gates = {g: [{**x, "V": np.asarray(x.get("V", (0, 0, 0)), float)} for x in v] for g, v in gates.items()}
        self.T0 = T0 = T_low
        self.v0 = v0 = np.sqrt(2 * K_B * T0 / mass)
        size = lambda V: float(np.sqrt((V**2).sum()))
        beams = tuple((x["T"] / T0, size(x["V"]) / v0) for v in gates.values() for x in v if size(x["V"]) > 0.05 * np.sqrt(2 * K_B * x["T"] / mass))
        # a table: reflected atoms are put on the two nearest speeds, and there may be a lowest energy. Steps of 0.1 keep what that does to the share of D below 0.3 % (0.36: 2 %)
        self.V, wV = speeds(1.0, max(T_top / T0, 1.0), beams, widest=0.1 if reflection is not None and reflection.fixed is None else 0.36)
        x, wx = angles_to_plane(P)
        self.S, self.P, self.J = len(self.V), P, len(self.V) * P
        self.c, self.v2 = np.outer(self.V, x).ravel(), np.repeat(self.V**2, P)
        self.q = np.outer(wV, wx).ravel() * 2 * np.pi / mesh.ND
        p = mesh.panels
        N = np.stack([p["p1"][:, 1] - p["p0"][:, 1], p["p0"][:, 0] - p["p1"][:, 0]], 1)
        out = N @ np.stack([mesh.ex, mesh.ey])                             # length x cosine in the plane, positive: leaves the gas
        self.leaving, self.into, self.length = np.clip(out, 0, None), np.clip(-out, 0, None), p["length"]
        self.n0 = max([sum(x["n"] for x in v) for v in gates.values()] or [1.0])
        self.gate = np.zeros((mesh.B, mesh.ND, self.J))
        for g, v in gates.items():
            for y in v:
                U, t = y["V"] / v0, y["T"] / T0
                along = (mesh.ex * U[0] + mesh.ey * U[1])[:, None]
                vz = np.sqrt(self.v2 - self.c**2)
                f = sum(np.exp(-((self.c - along)**2 + U[0]**2 + U[1]**2 - along**2 + (vz - s * U[2])**2) / t) for s in (1, -1)) / 2
                self.gate[p["label"] == g] += y["n"] / self.n0 * (np.pi * t)**-1.5 * f
        self.inflow = np.einsum("bd,bdj->b", self.into, self.gate * (self.q * self.c))
        # what one unit of f, the same in all directions, carries off a panel at every speed: re-emission is exact to the last atom
        self.unit = self.into.sum(1)[:, None] * (self.q * self.c).reshape(self.S, P).sum(1)
        self.E = 0.5 * mass * v0**2 * self.V**2 / EV                       # [eV]
        self.warm = None
        if thermal is not None:
            t = np.where(np.isfinite(thermal), thermal, T0)[:, None] / T0
            self.warm = np.exp(-self.V**2 / t) * self.unit
            self.warm /= self.warm.sum(1, keepdims=True)
        self._walls(reflection, x)

    def _walls(self, r, x):
        """chance (S, A) and spectrum (S, A, S) of reflection; weights that bring directions of arrival to the A cosines."""
        S, h = self.S, np.log(self.V[1] / self.V[0])
        cos = np.ones(1) if r is None else r.cos
        a = np.clip((self.leaving / self.length[:, None])[..., None] * x, 0, 1)
        self.at = np.maximum(1 - np.abs(a[..., None] - cos) * (len(cos) - 1), 0) if len(cos) > 1 else np.ones(a.shape + (1,))
        E, cos = np.meshgrid(self.E, cos, indexing="ij")
        if r is None:
            self.chance, self.spectrum = np.zeros(E.shape), np.zeros(E.shape + (S,))
            return
        # a speed point stands for a step in log V: the part of it above the lowest energy is reflected
        above = np.clip(np.log(self.V * self.v0 / np.sqrt(2 * r.lowest * EV / self.mass)) / h + 0.5, 0, 1) if r.lowest else np.ones(S)
        self.chance = r.rows(E, cos) * above[:, None]
        u = np.array([0.5]) if r.fixed is not None else (np.arange(40) + 0.5) / 40
        e = np.clip(r.energy(E, cos, u), self.E[0], None)
        i = np.clip(np.searchsorted(self.E, e, side="right") - 1, 0, S - 2)    # on two neighbouring speeds: number and energy exact
        f = np.clip((e - self.E[i]) / (self.E[i + 1] - self.E[i]), 0, 1)
        self.spectrum = np.zeros(E.shape + (S,))
        for k in range(len(u)):
            np.add.at(self.spectrum, (*np.indices(E.shape), i[..., k]), (1 - f[..., k]) / len(u))
            np.add.at(self.spectrum, (*np.indices(E.shape), i[..., k] + 1), f[..., k] / len(u))

    def wall(self, gout):
        """Arriving (B, S) and reflected or re-emitted (B, S) per second, caught (B) and stuck (B)."""
        flux = (self.leaving[:, :, None] * gout * (self.q * self.c)).reshape(self.mesh.B, self.mesh.ND, self.S, self.P)
        a = np.einsum("bdsp,bdpa->bsa", flux, self.at)
        come = a.sum(2)
        back = np.minimum(self.chance, (1 - self.zeta)[:, None, None])
        off = a * back
        em = np.einsum("bsa,sat->bt", off, self.spectrum)
        caught = self.zeta * come.sum(1)
        stuck = np.where(self.zeta < 1, come.sum(1) - caught - off.sum((1, 2)), 0.0)         # not cut off at 0: GMRES sends vectors with negative parts through here
        if self.warm is not None:
            em, stuck = em + stuck[:, None] * self.warm, np.zeros_like(stuck)
        return come, em, caught, stuck

    def sweep(self, em, sig=None, src=None, other=None):
        gin = self.gate + np.repeat(np.divide(em, self.unit, out=np.zeros_like(em), where=self.unit > 0), self.P, 1)[:, None, :]
        gout, mom, m = np.empty_like(gin), np.empty((self.mesh.K, 3, 9)), self.mesh
        a = lambda x: None if x is None else _p(x)
        self.lib.atom_sweep(_L(m.K), _L(m.B), _L(m.ND), _L(self.J), _p(m.xy), _p(m.tri), _p(m.nb), _p(m.order), _p(m.ex), _p(m.ey), _p(self.c), _p(self.v2), _p(self.q),
                            a(sig), a(src), a(other), _p(gin), _p(gout), _p(mom))
        return mom, gout

    def fields(self, m):
        """n, u, T per triangle in SI from moments per corner."""
        a = m[..., :4].mean(1)
        n = np.maximum(a[:, 0], 1e-14)
        u = a[:, 1:3] / n[:, None]
        return a[:, 0] * self.n0, u * self.v0, self.T0 * np.maximum(2 / 3 * (a[:, 3] / n - (u**2).sum(1)), 1e-3)

    def collisions(self, m, own=None, pair=None):
        """What sweep wants to know about collisions, from moments per corner (K, 3, 4); own and pair as in solve."""
        K = self.mesh.K
        n, u, T = self.fields(m)
        y = np.zeros((K, 3, 6))
        y[..., :3], y[..., 3] = m[..., :3], m[..., 3] / 1.5 - m[..., 0]
        y = dvm.limited(y)
        src, other = np.empty((K, 3, 5)), np.zeros((K, 4))
        src[..., 0], src[..., 1:3] = y[..., 0], y[..., 1:3] / y[..., :1]
        src[..., 3] = 1 + y[..., 3] / y[..., 0] - 2 / 3 * (src[..., 1:3]**2).sum(-1)
        a = np.zeros(K) if own is None else own(T) * np.maximum(n, 0)
        b, other[:, 2] = np.zeros(K), 1.0
        if pair is not None:
            b, w, t = pair(n, u, T)
            other[:, :2], other[:, 2] = w / self.v0, t / self.T0
        both = a + b
        share = np.divide(b, both, out=np.zeros(K), where=both > 0)
        src[..., 4], other[:, 3] = (1 - share)[:, None], share
        return np.ascontiguousarray(both / self.v0), np.ascontiguousarray(src), np.ascontiguousarray(other)

    def solve(self, *, own=None, pair=None, start=None, tol=1e-6, outer=25):
        """own: T [K] -> rate per density [m^3/s] of collisions in the gas itself. pair: (n, u, T) of this gas -> rate per molecule [1/s], velocity (K, 2), temperature
        of the Maxwellian after a collision with the other gas; per triangle. start: an earlier result. Returns fields per triangle, what arrives, sticks and is caught per panel [1/(m s)]."""
        K, B, S, M = self.mesh.K, self.mesh.B, self.S, 12 * self.mesh.K
        collide = own is not None or pair is not None
        sweeps = [0]

        def once(x, gate=True):
            em = np.maximum(x[M:].reshape(B, S), 0) if gate and collide else x[M:].reshape(B, S)
            em = em * self.length[:, None]
            sweeps[0] += 1
            args = ()
            if collide:
                args = self.collisions(x[:M].reshape(K, 3, 4), own, pair)
            if gate:
                mom, gout = self.sweep(em, *args)
            else:
                keep, self.gate = self.gate, np.zeros_like(self.gate)
                try:
                    mom, gout = self.sweep(em)
                finally:
                    self.gate = keep
            w = self.wall(gout)
            return np.concatenate([mom[..., :4].ravel(), (w[1] / self.length[:, None]).ravel()]), mom, gout, w

        x = np.zeros(M + B * S) if start is None else start["x"].copy()
        if start is None and collide:
            x = self.solve(tol=1e-3)["x"]
        history, its = [], []
        if not collide:                                                     # linear: only the re-emission is unknown
            y = once(x)[0]
            r = y - x
            r[:M] = 0
            A = lambda z: z - once(np.concatenate([np.zeros(M), z]), False)[0][M:]
            if np.linalg.norm(r[M:]) > 0:
                dx, info = gmres(LinearOperator((B * S,) * 2, matvec=A, dtype=float), r[M:], rtol=0.1 * tol, atol=0, restart=60, maxiter=5,
                                 callback=lambda _: None, callback_type="pr_norm")      # without this scipy counts single iterations in maxiter
                x[M:] += dx
                if info:
                    warnings.warn("atoms without collisions: not converged")
            y, mom, gout, w = once(x)
            x[:M] = y[:M]
        else:
            r = once(x)[0] - x
            error = lambda r, x: np.linalg.norm(r) / np.linalg.norm(x)
            history = [error(r, x)]
            while history[-1] > tol:
                if len(its) == outer:
                    warnings.warn(f"atoms: not converged, {history[-1]:.1e}")
                    break
                size, count = np.linalg.norm(x), [0]

                def jacobian(z):
                    e = 1e-6 * size / max(np.linalg.norm(z), 1e-300)
                    y = x + e * z
                    return (r - (once(y)[0] - y)) / e

                dx, _ = gmres(LinearOperator((len(x),) * 2, matvec=jacobian, dtype=float), r, rtol=1e-2, atol=0.3 * tol * size, restart=60, maxiter=3,
                              callback=lambda _: count.__setitem__(0, count[0] + 1), callback_type="pr_norm")
                its.append(count[0])
                step = 1.0
                while True:
                    y = x + step * dx
                    s = once(y)[0] - y
                    if np.linalg.norm(s) < (1 - step / 4) * np.linalg.norm(r) or step < 0.02:
                        break
                    step /= 2
                x, r = y, s
                history.append(error(r, x))
            _, mom, gout, w = once(x)
        come, em, caught, stuck = (y * self.n0 * self.v0 for y in w)
        n, u, T = self.fields(mom)
        a = mom.mean(1)
        unit = self.n0 * self.mass * self.v0**2
        half, n1 = 0.5 * self.mass * self.v0**2, a[:, 0]
        stress = a[:, 4:7]
        e, c = a[:, 3], a[:, 1:3] / np.maximum(n1, 1e-14)[:, None]
        heat = 0.5 * np.stack([a[:, 7] - 2 * (c[:, 0] * stress[:, 0] + c[:, 1] * stress[:, 1]) - c[:, 0] * e + 2 * n1 * (c**2).sum(1) * c[:, 0],
                               a[:, 8] - 2 * (c[:, 0] * stress[:, 1] + c[:, 1] * stress[:, 2]) - c[:, 1] * e + 2 * n1 * (c**2).sum(1) * c[:, 1]], 1)
        return {"n": n, "u": u, "T": T, "stress": stress * unit, "q": heat * unit * self.v0, "x": x, "arrive": come.sum(1), "emitted": em.sum(1), "caught": caught, "stuck": np.maximum(stuck, 0),
                "inflow": self.inflow * self.n0 * self.v0, "energy_arrive": (come * self.V**2).sum(1) * half, "energy_emitted": (em * self.V**2).sum(1) * half,
                "energy_in": np.einsum("bd,bdj->b", self.into, self.gate * (self.q * self.c * self.v2)) * self.n0 * self.v0 * half,
                "spectrum": come, "speed": self.V * self.v0, "energy_eV": self.E, "sweeps": sweeps[0], "gmres": its, "history": history}


# ---------------------------------------------------------------- collision rates
# Momentum transfer cross section of D with D2 [m^2], against the energy of the relative motion [eV]. From 0.0667 eV: Phelps, J. Phys. Chem. Ref. Data 19 (1990) 653,
# Table 8 (H on H2 at rest; two thirds of the energy of the H; interpolated by Phelps between about 0.1 and 500 eV). Below: 17.5e-20 (3.75 km/s / g)^0.9 for H with H2, Panarese & Longo,
# arXiv 1109.4763, from the collision integrals of Stallcop et al. 1996. D: the same at the same energy.
_LAB = np.array([.1, .133, .178, .237, .316, .422, .562, .75, 1, 1.334, 1.778, 2.371, 3.162, 4.217, 5.623, 7.499, 10, 13.34, 17.78, 23.71, 31.62, 42.17, 56.23, 74.99, 100, 133.4])
_PHELPS = np.array([15.1, 13.8, 12.7, 11.5, 10.3, 9.4, 8.3, 7.4, 6.6, 5.9, 5.1, 4.4, 3.75, 3.2, 2.7, 2.26, 1.87, 1.56, 1.23, .98, .77, .58, .43, .305, .214, .15])
_COLD = np.array([0.002, 0.06])
_IAEA = np.array([.1, .1995, .5012, 1, 1.995, 5.012, 10, 19.95, 50.12, 100])
_A02 = 0.280028                                                                                            # Bohr radius squared [1e-20 m^2]
CROSS_PAIR = {
    "phelps": (np.concatenate([_COLD, _LAB * 2 / 3]), 1e-20 * np.concatenate([17.5 * (0.04883 / _COLD)**0.45, _PHELPS])),
    # Krstic & Schultz, IAEA Atomic and Plasma-Material Interaction Data for Fusion 8 (1998), Table 5.5, D + D2, momentum transfer: the other end of what is known
    "iaea": (_IAEA, 1e-20 * _A02 * np.array([78.6912, 63.7461, 38.0477, 20.8663, 7.827, 2.73617, 1.33232, .635591, .196167, .0707607])),
}
# D with D: 3/2 of the viscosity cross section, the same volume, Table 4.2 (even scattering in all directions with the same viscosity)
CROSS_OWN = (_IAEA, 1.5e-20 * _A02 * np.array([62.62015, 52.66611, 42.10986, 32.24829, 27.32068, 15.27850, 7.530194, 3.431649, 1.133861, .47125]))


def speed_rate(cross, mass):
    """g -> g Q(g) [m^3/s]; cross: (energy of the relative motion [eV], Q [m^2]), straight lines in log-log, going on at the ends; mass: reduced mass [kg]."""
    x, y = np.log(cross[0]), np.log(cross[1])

    def rate(g):
        e = np.log(0.5 * mass * np.maximum(g, 1.0)**2 / EV)
        i = np.clip(np.searchsorted(x, e) - 1, 0, len(x) - 2)
        return g * np.exp(y[i] + (e - x[i]) * (y[i + 1] - y[i]) / (x[i + 1] - x[i]))
    return rate


def own_rate(rate, mass):
    """T -> BGK rate [m^3/s] that gives the viscosity of a gas with g Q(g) = rate(g), even scattering: half the mean with weight y^6 exp(-y^2), y = g / sqrt(4 k T / m)."""
    y = np.linspace(0.01, 6, 600)
    w, T = y**6 * np.exp(-y * y), np.geomspace(20, 1e7, 140)
    r = [0.5 * w @ rate(y * np.sqrt(4 * K_B * t / mass)) / w.sum() for t in T]
    return lambda t: np.interp(np.log(t), np.log(T), r)


def pair_rate(rate):
    """(s, slip) -> mean of g Q(g) [m^3/s] over the pairs of two Maxwellians with weight g^2: the exchange of momentum and energy. s = k (T1/m1 + T2/m2), slip = |u1 - u2|^2 [(m/s)^2]."""
    g, part = np.geomspace(100, 3e6, 240), np.linspace(0, 1, 21)
    x, a = np.polynomial.hermite.hermgauss(48)
    r, b = np.polynomial.laguerre.laggauss(24)
    wide = np.sqrt((1 - part) / 1.5)[None, :, None, None] * g[:, None, None, None]
    v2 = (np.sqrt(part)[None, :, None, None] * g[:, None, None, None] + wide * x[:, None])**2 + wide**2 * r
    weight = a[:, None] * b * v2
    table = np.log((weight * rate(np.sqrt(v2))).sum((2, 3)) / weight.sum((2, 3)))
    lg = np.log(g)

    def mean(s, slip):
        square = 3 * s + slip
        p = np.clip((0.5 * np.log(square) - lg[0]) / (lg[1] - lg[0]), 0, len(lg) - 1.001)
        q = np.clip(slip / square, 0, 1) * (len(part) - 1.001)
        i, j = p.astype(int), q.astype(int)
        p, q = p - i, q - j
        return np.exp((1 - p) * ((1 - q) * table[i, j] + q * table[i, j + 1]) + p * ((1 - q) * table[i + 1, j] + q * table[i + 1, j + 1]))
    return mean


def stress_rate(rate):
    """s = k (T1/m1 + T2/m2) -> mean of g Q(g) [m^3/s] with weight y^6 exp(-y^2), y^2 = g^2 / (2 s): how pairs of two Maxwellians wear down each other's shear stress."""
    y = np.linspace(0.01, 6, 600)
    w, x = y**6 * np.exp(-y * y), np.geomspace(1e4, 1e13, 240)
    r = [w @ rate(y * np.sqrt(2 * v)) / w.sum() for v in x]
    return lambda s: np.interp(np.log(s), np.log(x), r)


def after(m1, u1, T1, m2, u2, T2, a=None):
    """Velocity and temperature of the Maxwellian for molecules 1 after a collision with 2 (Bobylev et al. 2018, equations 14 and 15). a: how far the velocity goes towards that of 2,
    (rate of momentum exchange / rate of the collisions) m2 / (m1 + m2); default: both rates equal, as in EIRENE's modbgk.f, then u is the mean velocity of the pair."""
    a = np.broadcast_to(m2 / (m1 + m2) if a is None else a, np.shape(T1))
    return u1 + a[:, None] * (u2 - u1), T1 + 2 * m1 * a / (m1 + m2) * (T2 - T1) + m1 * a / (3 * K_B) * (2 * m2 / (m1 + m2) - a) * ((u1 - u2)**2).sum(1)


class Pair:
    """Collisions between gases 1 and 2, scattering even in all directions with g Q(g) = rate(g); own1, own2: T -> BGK rates [m^3/s] inside the gases.
    The model of Bobylev et al. gives the exchange of momentum and energy of the Boltzmann equation with any number of collisions; that number is "to be fit to the Boltzmann rates".
    Here it gives the viscosity of the mixture: rate of all collisions of gas 1 = its pressure / its partial viscosity, McCormack 1973, as written out by Ho et al., Int. J. Heat
    Mass Transfer 96 (2016) 29, equations A.2, A.5 and A.6 (at equal temperatures; here at the mean relative speed of the pairs). For two halves of one gas that is the BGK model of
    the whole. Never below half the rate of momentum exchange, where the model stops being positive (their Proposition 2)."""

    def __init__(self, m1, m2, own1, own2, rate):
        self.m, self.own, self.momentum, self.stress = (m1, m2), (own1, own2), pair_rate(rate), stress_rate(rate)

    def __call__(self, n1, T1, n2, T2, slip):
        """collisions with the other gas per molecule 1 [1/s], a for after(), the same for 2"""
        (m1, m2), n, T = self.m, (np.maximum(n1, 1e-300), np.maximum(n2, 1e-300)), (T1, T2)
        s = K_B * (T1 / m1 + T2 / m2)
        x, y, f = self.momentum(s, slip), self.stress(s + slip / 3), m1 * m2 / (m1 + m2)**2
        own = [n[k] * self.own[k](T[k]) if self.own[k] is not None else 0.0 for k in (0, 1)]
        total = [own[k] + f * n[1 - k] * (2 * x + self.m[1 - k] / self.m[k] * y) for k in (0, 1)]
        across = [f * n[1 - k] * (2 * x - y) for k in (0, 1)]
        out = []
        for k in (0, 1):
            r = (total[0] * total[1] - across[0] * across[1]) / (total[1 - k] + across[k]) - own[k]
            r = np.maximum(r, x * n[1 - k] / 2)
            out += [r, x * n[1 - k] / r * self.m[1 - k] / (m1 + m2)]
        return out


def eirene_rate(b0, scale):
    """AMMONX: exp(b0) T^0.25 cm^3/s, T in eV times the isotope factor, not below ln T = -2.3 (xstel.f)."""
    return lambda T: 1e-6 * np.exp(b0 + 0.25 * np.maximum(np.log(np.asarray(T, float) * K_B / EV * scale), -2.3))


class Rates:
    """own(T): D with D [m^3/s]. meet(n_D, T_D, n_D2, T_D2, slip): as Pair, 1 = D, 2 = D2. molecules: T -> BGK rate of D2 with D2, None: no such collisions."""

    def __init__(self, collisions, symmetric=False, cross="phelps", molecules=None, atoms=True):
        if collisions == "eirene":
            self.own = eirene_rate(-21.322, 0.5)
            one, other = eirene_rate(-20.669, 1.0), eirene_rate(-20.669, 1.0 if symmetric else 0.25)       # not the same in EIRENE: masses on the reaction cards
            M = M_D + M_D2

            def meet(na, Ta, nm, Tm, slip):
                T = (M_D2 * Ta + M_D * Tm) / M
                return one(T) * nm, M_D2 / M, other(T) * na, M_D / M
            self.meet = meet
        else:
            self.own = own_rate(speed_rate(CROSS_OWN, M_D / 2), M_D)
            self.meet = Pair(M_D, M_D2, self.own if atoms else None, molecules, speed_rate(CROSS_PAIR[cross], M_D * M_D2 / (M_D + M_D2)))


# ---------------------------------------------------------------- D and D2 together
PAIRS = ("D2-D2", "D-D2", "D-D")


def solve(geometry, mesh_size, gates, *, atoms=None, collisions="eirene", reflection=None, symmetric=False, cross="phelps", pairs=PAIRS, zeta_pump=0.3, zeta_pump_atoms=None, absorbance=None,
          T_wall=300.0, T_reflect=None, released=None, D=24, P=4, mesh=None, rate=None, tol=1e-5, outer=40, start=None):
    """gates: D2 as in dvm.solve. atoms: the same for D, gate -> {"n", "T", "V"} or a list; without atoms this is model.solve. reflection: Reflection; None: every D sticks.
    collisions: "eirene" (its rates; symmetric=True: D2 on D as often as D on D2, which keeps momentum and energy), "real" or "none", as in model.py; here the D2 is one gas, without
    temperature groups. rate: T -> another BGK rate for D2 with D2. pairs: which collisions take place. zeta_pump_atoms: chance that the pump catches a D (default: as D2). tol: change of what leaves, of densities and of temperatures.
    Result: "fractions" of the D nuclei that come in, by exit; "D", "D2": the same as D and as D2; "atoms": fields of D and what it does at every panel; "molecules": dvm.solve;
    "exchange": momentum [N/m, two directions] and energy [W/m] that the D lose to the D2 and that the D2 receive; "balance": nuclei out / nuclei in."""
    kw = dict(zeta_pump=zeta_pump, absorbance=absorbance, T_wall=T_wall, T_reflect=T_reflect, released=released, D=D)
    if not atoms:
        return model.solve(geometry, mesh_size, gates, collisions=collisions, mesh=mesh, **kw)
    if collisions not in model.COLLISIONS:
        raise ValueError(f"collisions: {collisions!r}, must be one of {', '.join(model.COLLISIONS)}")
    t0 = time.perf_counter()
    if mesh is None:
        panels, nodes, triangles, _ = build_mesh(geometry, mesh_size)
        mesh = dvm.Mesh(nodes, triangles, panels, D)
    p, label, w = mesh.panels, mesh.panels["label"], mesh.area
    parts = lambda gates: {g: [{**x, "V": np.asarray(x.get("V", (0, 0, 0)), float)} for x in ([v] if isinstance(v, dict) else v)] for g, v in gates.items()}
    gates, atoms = parts(gates), parts(atoms)
    exits = [str(g) for g in dict.fromkeys(label) if str(g).startswith("gate")]
    unknown = sorted((set(atoms) | set(gates)) - set(exits))
    if unknown:
        raise ValueError(f"gate(s) {unknown} not on the panels; the panels have {sorted(exits)}")
    gates = {**{g: [] for g in exits}, **gates}
    absorb = complete_absorbance(p, absorbance, zeta_pump)
    zeta = panel_zeta(p, zeta_pump, absorb)
    zeta_a = panel_zeta(p, zeta_pump if zeta_pump_atoms is None else zeta_pump_atoms, absorb)
    T_panel = panel_temperatures(p, T_wall, gate_temperatures(p, gates, absorb, T_reflect))[1]
    warm = lambda m, x: x["T"] + m * (x["V"]**2).sum() / (3 * K_B)
    hot_m = max([warm(M_D2, x) for v in gates.values() for x in v] + [np.nanmax(T_panel)])
    hot = max([warm(M_D, x) for v in atoms.values() for x in v] + [hot_m])
    low = min([np.nanmin(T_panel)] + [x["T"] for v in (*atoms.values(), *gates.values()) for x in v])
    gas = Gas(mesh, atoms, mass=M_D, zeta=zeta_a, T_low=low, T_top=hot, reflection=reflection, P=P)
    meet = collisions != "none" and "D-D2" in pairs
    if collisions == "none" or "D2-D2" not in pairs:
        kind = dict(rate=1e-40 if meet else 0)                              # with exactly 0 dvm.solve leaves out the collisions with the partner as well
    else:
        kind = dict(rate=model.rate_eirene, accelerate=True) if collisions == "eirene" else dict(rate=model.rate_d2, prandtl=2 / 3, es=True, accelerate=True)
    if rate is not None and callable(kind["rate"]):
        kind["rate"] = rate
    rates = Rates(collisions, symmetric, cross, kind["rate"] if callable(kind["rate"]) else None, "D-D" in pairs) if collisions != "none" else None
    own = rates.own if rates is not None and "D-D" in pairs else None
    mine = np.zeros(mesh.B) if released is None else np.asarray(released(p) if callable(released) else released, float)
    total = None
    a = start["atoms"] if start else None
    s = start["molecules"] if start else None
    T_max, history = hot_m, []
    if a is None:
        a = gas.solve(tol=1e-3 if meet or own else tol)

    def with_molecules(n, u, T):
        slip = ((s["u"] - u)**2).sum(1)
        r, share = rates.meet(np.maximum(n, 0), T, np.maximum(s["n"], 0), s["T"], slip)[:2]
        return (r, *after(M_D, u, T, M_D2, s["u"], s["T"], share))

    for rounds in range(1, outer + 1):
        old = (a, s)
        partner = None
        if meet and s is not None:
            slip = ((s["u"] - a["u"])**2).sum(1)
            r, share = rates.meet(np.maximum(a["n"], 0), a["T"], np.maximum(s["n"], 0), s["T"], slip)[2:]
            partner = (r, *after(M_D2, s["u"], s["T"], M_D, a["u"], a["T"], share))
            if partner[2].max() > T_max:
                T_max = 1.3 * partner[2].max()
        s = dvm.solve(geometry, mesh_size, gates, **{**kw, **kind, "released": mine + a["stuck"] / 2 / p["length"]}, mesh=mesh, partner=partner, T_max=T_max, start=s, tol=0.1 * tol if rounds > 2 or not meet else 1e-4)
        a = gas.solve(own=own, pair=with_molecules if meet else None, start=a if meet or own else None, tol=0.1 * tol)
        out_a = {g: a["caught"][label == ("pump" if g == "pumped" else g)].sum() for g in ("pumped", *exits)}
        out_m = {g: 2 * s["fractions"][g] * s["inflow"] for g in ("pumped", *exits)}
        enter = a["inflow"].sum() + 2 * s["inflow"] - old[0]["stuck"].sum()
        now = np.array([*out_a.values(), *out_m.values()]) / enter
        change = np.inf if total is None else np.abs(now - total).max()
        if old[1] is not None:
            f = lambda x, y, n: (w * n * np.abs(x - y)).sum() / (w * n * np.abs(y)).sum()
            change = max(change, f(a["n"], old[0]["n"], 1), f(s["n"], old[1]["n"], 1), f(a["T"], old[0]["T"], a["n"]), f(s["T"], old[1]["T"], s["n"]))
        total = now
        history.append(change)
        if change < tol:
            break
    else:
        warnings.warn(f"D and D2 do not settle in {outer} rounds: change {change:.1e}")
    result = {"fractions": {g: (out_a[g] + out_m[g]) / enter for g in out_a}, "D": {g: v / enter for g, v in out_a.items()}, "D2": {g: v / enter for g, v in out_m.items()},
              "inflow": enter, "balance": now.sum(), "atoms": a, "molecules": s, "n": s["n"], "u": s["u"], "T": s["T"], "mesh": mesh, "rounds": rounds, "history": history, "collisions": collisions,
              "gas": gas, "time_solve": time.perf_counter() - t0}
    if meet:
        r, u, T = with_molecules(a["n"], a["u"], a["T"])
        give = lambda m, r, n, u0, T0, u, T: (m * (w * r * n) @ (u - u0), (w * r * n) @ (1.5 * K_B * (T - T0) + 0.5 * m * ((u**2).sum(1) - (u0**2).sum(1))))
        lost, got = give(M_D, r, a["n"], a["u"], a["T"], u, T), give(M_D2, partner[0], s["n"], s["u"], s["T"], *partner[1:])
        result["exchange"] = {"momentum": (-lost[0], got[0]), "energy": (-lost[1], got[1])}
        result["met"] = (w * r * a["n"]).sum()                              # collisions of D with D2 [1/(m s)]
    return result
