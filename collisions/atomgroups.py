"""D atoms in temperature groups, next to D2 in temperature groups (design: docs/research/2026-12-28-atoms-groups-design.md). Used by atoms.solve(ratio=...); the solver for the D2 groups is groups.solve.

Every group of D and every group of D2 is a gas of its own with its density, flow, temperature, stress and heat flux; every pair of groups collides as two gases of a mixture.
  How many collisions: Bobylev et al. 2018, the mean of g Q(g) that gives the exchange of momentum and energy of the Boltzmann equation.
  What comes out: Bobylev & Gamba 2006, the products of a mixture of Maxwell gases for any masses (products.c), plus McCormack's correction of stress and heat flux, as atoms.Pair.
  Where it goes: every product to the group in whose range its mean energy is, seen from the flow of D2 group 0 there and expressed as a temperature. So a stream keeps its group as long as it keeps its
  energy, as at gates and walls. (groups.exchange, D2 with D2, goes by temperature alone.) D and D2 have the same limits, in units of the local temperature of D2 group 0; at gates and walls of the coldest wall.
  D with D of the same group: ES-BGK with the viscosity of D. What a wall reflects: to the group of the temperature that goes with its mean energy, every atom at its own speed.
With one group each the exchange is that of atoms.Pair. The parts are published, the combination is ours; nothing is fitted."""
import ctypes
import hashlib
import os
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np

from collisions import dvm
from collisions.atoms import CROSS_OWN, M_D, Gas, Pair, sensible, speed_rate, speeds
from collisions.groups import divide, energies, hottest, times, width
from radiosity.constants import K_B, M_D2

_SOURCE = Path(__file__).with_name("products.c")
_p, _L, _D = dvm._p, ctypes.c_long, ctypes.c_double


@lru_cache(1)
def _library():
    cpu = next((x for x in open("/proc/cpuinfo") if x.startswith("model name")), "") if os.path.exists("/proc/cpuinfo") else ""
    out = Path(tempfile.gettempdir()) / f"products_{os.getuid()}_{hashlib.sha1(_SOURCE.read_bytes() + cpu.encode()).hexdigest()[:12]}.so"
    if not out.exists():
        tmp = out.with_suffix(f".{os.getpid()}.so")
        subprocess.run(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(_SOURCE), "-o", str(tmp), "-lm"], check=True)
        os.replace(tmp, out)
    return ctypes.CDLL(str(out))


@lru_cache(1)
def _between():
    """Collisions of D with D of another group"""
    return Pair(M_D, M_D, speed_rate(CROSS_OWN, M_D / 2))


def correction(m, k, r6, r8):
    """What McCormack's shares of stress and heat flux (atoms.Pair.kept) are above those of products.c summed over s. r6, r8: mean rates over that of momentum."""
    a, b = k / (m + k), m / (m + k)
    stress, stress_other, heat, heat_other = Pair.kept(None, m, k, r6, r8)
    return np.stack([stress - b**2, stress_other - a**2, heat - b**3 - 5 / 3 * a * a * b, heat_other - 8 / 3 * a**3], -1)


def meeting(pair, one, two):
    """Every group of one with every group of two: (u, T) (N, K, 2), (N, K). Rate per pair of particles [m^3/s] and the ratios r6 and r8 of correction, all (N one, N two, K)."""
    slip = ((one[0][:, None] - two[0][None])**2).sum(-1)
    s = K_B * (one[1][:, None] / pair.m[0] + two[1][None] / pair.m[1])
    x = pair.momentum(s, slip)
    return x, pair.six(s + slip / 3) / x, pair.eight(s + slip / 3) / x


def nothing(N, K):
    """number, momentum / m, second moments, v v^2 of what is made, all zero: as groups.exchange returns them"""
    return np.zeros((N, K)), np.zeros((N, K, 2)), np.zeros((N, K, 4)), np.zeros((N, K, 2))


def products(into, m, k, rate, one, two, T0, limits, extra=None, flow=None):
    """Adds to into (nothing) what the particles one (mass m) become after meeting two (mass k). one, two: (n, u, T, dev, heat) per group and cell. rate (A, B, K): collisions per second and volume.
    extra (A, B, K, 4): see products.c. T0 (K) [K], limits as in groups.solve. flow (K, 2): velocity from which the energy of a product is seen, that decides its group; None: temperature alone."""
    f = lambda x: np.ascontiguousarray(x, float)
    x = [f(y) for y in (rate, *one[1:], *two[1:], T0, limits, width(limits) if len(limits) else np.ones(1))]
    e, v = (None if y is None else f(y) for y in (extra, flow))
    A, B, K = rate.shape
    _library().products(_L(K), _L(A), _L(B), _L(len(limits) + 1), _D(k / (m + k)), _D(K_B / m), _p(x[0]), None if e is None else _p(e), *(_p(y) for y in x[1:-2]), None if v is None else _p(v), *(_p(y) for y in x[-2:]), *(_p(y) for y in into))


class Anderson:
    """Anderson mixing (Anderson 1965; form of Walker & Ni, SIAM J. Numer. Anal. 49 (2011) 1715) for x = g(x): from the last few x and g(x) the combination with the smallest change."""

    def __init__(self, depth=6):
        self.depth, self.x, self.f, self.old = depth, [], [], None

    def __call__(self, x, g):
        """The next x."""
        f = g - x
        if self.old is not None:
            self.x.append(x - self.old[0])
            self.f.append(f - self.old[1])
            self.x, self.f = self.x[-self.depth:], self.f[-self.depth:]
        self.old = x, f
        if not self.f:
            return g
        F = np.stack(self.f, 1)
        share = np.linalg.lstsq(F, f, rcond=1e-6)[0]
        return g - (np.stack(self.x, 1) + F) @ share


class AtomGroups:
    """gates: label -> list of {"n", "T", "V"} of D. rates: atoms.Rates("real"). pairs: as atoms.solve. zeta (B): share of the D caught per panel."""
    SWEEPS = {True: 4, False: 30}       # per round, with and without mixing
    by_energy = True                    # products to a group by their energy; False: by temperature alone, as until 2026-12-28, for comparison

    def __init__(self, mesh, gates, *, zeta, reflection, rates, pairs, P=4, arriving=None, mixing=True):
        self.mixing_on = mixing
        self.passes = self.SWEEPS[mixing]                                        # sweeps of all groups per solution of D2 group 0
        self.arriving, self.molecules = arriving or {}, "D2-D2" in pairs
        self.mesh, self.gates, self.zeta, self.reflection, self.rates, self.P = mesh, gates, zeta, reflection, rates, P
        self.meet, self.own = "D-D2" in pairs, "D-D" in pairs
        self.warm = lambda x: x["T"] + M_D * (x["V"]**2).sum() / (3 * K_B)

    def temperatures(self):
        """[K], of all that comes in"""
        return [self.warm(x) for v in self.gates.values() for x in v] + [hottest(a, M_D) for a in self.arriving.values()]

    def knocked(self, k, low, v0):
        """Beams of D2 that a beam of D at a gate makes in cold D2 (products.c, eight values of s), those of group k: (temperature, drift) in units low T0 and sqrt(low) v0. The speeds of the group must
        resolve them: sorted by energy, narrow beams come into hot groups. Without a beam of D: nothing."""
        out = []
        for x in (x for v in self.gates.values() for x in v if (x["V"]**2).any()):
            s, U2 = np.linspace(0, 1, 8), (x["V"]**2).sum()
            T = self.T0 + 8 / 9 * (1 - s) * (x["T"] - self.T0) + M_D2 / (3 * K_B) * 4 / 9 * s * (1 - s) * U2
            u = 2 / 3 * (1 - s) * np.sqrt(U2)
            number = np.searchsorted(self.limits, (T + M_D2 / (3 * K_B) * u**2) / self.T0)
            out += [(round(t / self.T0 / low, 2), round(float(y / low**0.5 / v0), 2)) for t, y, g in zip(T, u, number) if g == k and y > 0]
        return tuple(out)

    def begin(self, T0, limits):
        """Speeds, inflow and empty groups. T0: temperature of the coldest wall, limits as in groups.solve. Units of every group: T0 and its speed."""
        self.T0, self.limits, N, mesh = T0, limits, len(limits) + 1, self.mesh
        self.n0 = max([sum(x["n"] for x in v) for v in self.gates.values()] + [0.0]) or 1.0
        v0 = np.sqrt(2 * K_B * T0 / M_D)
        fastest = [energies(a, M_D)[0].max() / 5.2**2 for a in self.arriving.values()]
        low, top = min(self.temperatures() + [T0]) / T0, max(self.temperatures() + [2 * limits[0] * T0] + fastest) / T0
        beams = tuple((x["T"] / T0, float(np.sqrt((x["V"]**2).sum())) / v0) for v in self.gates.values() for x in v if (x["V"]**2).sum() > (0.05**2) * 2 * K_B * x["T"] / M_D)
        V, w = speeds(low, top, beams, widest=0.1 if self.reflection is not None and self.reflection.fixed is None else 0.36)
        h = np.log(V[1] / V[0])
        ends, starts = np.append(2 * limits, np.inf), np.append(0.0, limits)                    # the range of a group and a factor 2 above
        self.slices, self.parts, chance = [], [], {}
        for g, a in self.arriving.items():
            chance[g] = divide(*energies(a, M_D), limits, T0)[0]
        whole = Gas(mesh, {}, mass=M_D, zeta=self.zeta, T_low=T0, T_top=T0, reflection=self.reflection, P=self.P, points=(V, w), n0=self.n0)
        if self.reflection is None:
            whole.chance, whole.spectrum, whole.at = np.zeros((len(V), 1)), np.zeros((len(V), 1, len(V))), np.ones((mesh.B, mesh.ND * self.P, 1))
        self.V, self.chance, self.spectrum, self.at = V, whole.chance, whole.spectrum, whole.at.reshape(mesh.B, -1, whole.at.shape[-1])
        number = lambda x: min(int(np.searchsorted(limits, self.warm(x) / T0, side="right")), N - 1)
        for k in range(N):
            gas = {g: [x for x in v if number(x) == k] for g, v in self.gates.items() if g not in self.arriving}
            fast = max([5.2 * ends[k]**0.5] + [np.sqrt((x["V"]**2).sum()) / v0 + 5.2 * (x["T"] / T0)**0.5 for v in gas.values() for x in v])
            a, b = int(np.searchsorted(V, 0.1 * starts[k]**0.5 / np.exp(h / 2))), min(int(np.searchsorted(V, fast)) + 1, len(V))
            a, b = (0 if k == 0 else a), (len(V) if k == N - 1 else b)
            q = h * V[a:b]**3
            q[0] /= 1 - np.exp(-3 * h)                                          # below the first speed: constant there, as in speeds()
            self.slices.append(slice(a, b))
            self.parts.append(Gas(mesh, gas, mass=M_D, zeta=self.zeta, T_low=T0, T_top=T0, P=self.P, points=(V[a:b], q), n0=self.n0, arriving=self._members(k, chance, V[b - 1] * v0) if chance else None))
        K = mesh.K
        middle = np.concatenate([[1.0], limits * width(limits)[1:]**0.5])
        self.n, self.u, self.T = np.zeros((N, K)), np.zeros((N, K, 2)), np.tile(T0 * middle[:, None], (1, K))
        self.dev, self.heat, self.cut = np.zeros((N, K, 3)), np.zeros((N, K, 2)), np.zeros(N)
        self.em = np.zeros((N, mesh.B, len(V)))                                 # reflected atoms per group, panel and speed [n0 v0 per second]
        self.wall, self.sticking = [None] * N, np.zeros(mesh.B)                  # sticking: D per panel [n0 v0 per second]
        self.mixing, self.before = Anderson(), None
        self.loss, self.made = np.zeros((N, K)), nothing(N, K)

    def _members(self, k, chance, fastest):
        """The atoms of group k that come in one by one: each belongs to every group in part (groups.divide). Those too fast for the speeds of the group go to the next."""
        out = {}
        for g, a in self.arriving.items():
            speed = np.sqrt((np.asarray(a["velocity"], float)**2).sum(1))
            if k < len(self.limits):
                far = speed > fastest
                chance[g][far, k + 1] += chance[g][far, k]
                chance[g][far, k] = 0
            w = np.asarray(a["strength"], float) * chance[g][:, k]
            some = w > 0
            if some.any():
                out[g] = {"place": np.asarray(a["place"], float)[some], "velocity": np.asarray(a["velocity"], float)[some], "strength": w[some]}
        return out

    def collide(self, n, u, T, dev, heat):
        """Collisions of the D groups among each other and with the D2 groups given here: remembered for sweep. Returns what they do to the D2: loss, number, momentum, second and third moments as groups.exchange."""
        N, K = n.shape
        mine, other, flow = (self.n, self.u, self.T, self.dev, self.heat), (n, u, T, dev, heat), u[0] if self.by_energy else None
        self.loss, self.made = np.zeros((N, K)), nothing(N, K)
        out = (np.zeros((N, K)), *nothing(N, K))
        if self.meet:
            x, r6, r8 = meeting(self.rates.meet, (self.u, self.T), (u, T))
            self.loss += np.einsum("ijc,jc->ic", x, n)
            out[0][:] += np.einsum("ijc,ic->jc", x, self.n)
            both = x * self.n[:, None] * n[None]
            products(self.made, M_D, M_D2, both, mine, other, T[0], self.limits, correction(M_D, M_D2, r6, r8), flow)
            products(out[1:], M_D2, M_D, both.transpose(1, 0, 2), other, mine, T[0], self.limits, correction(M_D2, M_D, r6, r8).transpose(1, 0, 2, 3), flow)
        if self.own:
            r = self.rates.prandtl * self.rates.own(self.T) * self.n            # ES-BGK: fewer collisions, that keep half of the stress with the opposite sign
            self.loss += r
            made, v = r * self.n, K_B / M_D * self.T
            num, mom, sec, third = self.made
            c = np.concatenate([self.dev, -self.dev[..., :1] - self.dev[..., 2:]], -1) * (1 - 1 / self.rates.prandtl) + v[..., None] * np.array([1.0, 0, 1, 1])
            num += made
            mom += made[..., None] * self.u
            sec += made[..., None] * (c + np.stack([self.u[..., 0]**2, self.u[..., 0] * self.u[..., 1], self.u[..., 1]**2, 0 * v], -1))
            third += made[..., None] * (self.u * ((self.u**2).sum(-1) + 3 * v)[..., None] + 2 * times(c, self.u))
            if N > 1:
                x, r6, r8 = meeting(_between(), (self.u, self.T), (self.u, self.T))
                x[np.arange(N), np.arange(N)] = 0
                self.loss += np.einsum("ijc,jc->ic", x, self.n)
                products(self.made, M_D, M_D, x * self.n[:, None] * self.n[None], mine, mine, T[0], self.limits, correction(M_D, M_D, r6, r8), flow)
        return out

    def filled(self, k, share=1e-7):
        """Is there anybody in group k? Not if collisions, walls and gates bring less than this share of all."""
        w = self.mesh.area
        return bool(self.parts[k].gate.any()) or self.made[0][k] @ w > share * (self.made[0].sum(0) @ w) or self.em[k].sum() > share * self.em.sum()

    def sweep(self):
        """All groups once, with the collisions of collide and the reflected atoms of the last sweep. Returns the change of the density, sum over the groups of |change| (K)."""
        before, N, K, w = self.n.copy(), len(self.n), self.mesh.K, self.mesh.area
        num, mom, sec, third = self.made
        off = []
        for k, (g, sl) in enumerate(zip(self.parts, self.slices)):
            if not self.filled(k):
                self.n[k], self.wall[k] = 0.0, None
                off.append(None)
                continue
            # what is made: one Gaussian with this velocity, temperature tensor and heat flux
            d = np.maximum(num[k], 1e-300)
            x = mom[k] / d[:, None]
            cov = sec[k] / d[:, None] - np.stack([x[:, 0]**2, x[:, 0] * x[:, 1], x[:, 1]**2, 0 * d], 1)
            t = np.maximum(cov[:, [0, 2, 3]].sum(1) / 3, 1e-4 * g.v0**2)
            q = third[k] / d[:, None] - x * ((x**2).sum(1) + 3 * t)[:, None] - 2 * times(cov, x)
            some = num[k] > 0
            src, other = np.zeros((K, 3, 8)), np.zeros((K, 9))
            loss = np.maximum(self.loss[k], 1e-300)
            src[..., 0] = np.where(some, num[k] / loss / self.n0, 0)[:, None]
            L, iso = 2 * cov / g.v0**2, 2 * t / g.v0**2
            other[:, :2] = np.where(some[:, None], x / g.v0, 0)
            ok = some & sensible(L, iso)
            other[:, 2:6] = np.where(ok[:, None], L, np.where(some, iso, 1.0)[:, None] * np.array([1.0, 0, 1, 1]))
            other[:, 6], other[:, 7:] = 1.0, np.where(ok[:, None], q / g.v0**3, 0)
            m, gout = g.sweep(self.em[k][:, sl], np.ascontiguousarray(self.loss[k] / g.v0), src, other)
            n, u, T, dev, heat = g.fields(m)
            good = (n > 1e-13 * self.n0) & (T > 2e-3 * self.T0)
            n_ = np.where(good, n, 0.0)
            # where the density undershoots it is cut to zero; then keep the number of collisions of the group, as in groups.solve
            true, cut = (self.loss[k] * w) @ n, (self.loss[k] * w) @ n_
            below = (self.loss[k] * w) @ np.maximum(-n, 0)
            self.cut[k] = below / (below + cut) if below > 0 else 0.0
            self.n[k] = n_ * (true / cut if cut > 0 and true > 0 else 1.0)
            some = good[:, None]
            self.u[k], self.dev[k], self.heat[k] = np.where(some, u, 0), np.where(some, dev, 0), np.where(some, heat, 0)
            self.T[k] = np.where(good, T, self.T0 * (1.0 if k == 0 else self.limits[k - 1] * width(self.limits)[k]**0.5))
            off.append(self._arrive(k, gout))
        self._sort(off)
        self.sticking = sum((np.maximum(x[2], 0) for x in self.wall if x is not None), np.zeros(self.mesh.B))
        return np.abs(self.n - before).sum(0)

    def _arrive(self, k, gout):
        g, sl, B = self.parts[k], self.slices[k], self.mesh.B
        flux = (g.leaving[:, :, None] * gout * (g.q * g.c)).reshape(B, self.mesh.ND, g.S, g.P)
        a = flux.transpose(0, 2, 1, 3).reshape(B, g.S, -1) @ self.at                          # panel, speed, cosine
        come = a.sum(2)
        away = a * np.minimum(self.chance[sl], (1 - self.zeta)[:, None, None])
        caught = self.zeta * come.sum(1)
        self.wall[k] = come, caught, np.where(self.zeta < 1, come.sum(1) - caught - away.sum((1, 2)), 0.0)
        return away.reshape(B, -1) @ self.spectrum[sl].reshape(-1, len(self.V))

    def _sort(self, off):
        """Reflected atoms to the groups: those of one group and panel together, by the temperature that goes with their mean energy E: E / 2 k. Spread over the width of a group, so that nothing jumps."""
        self.reflected = np.zeros((self.mesh.B, len(self.V)))
        N, em = len(self.n), np.zeros_like(self.em)
        low, top = np.append(0.0, self.limits), np.append(self.limits, np.inf)
        for y in off:
            if y is None:
                continue
            self.reflected += y
            number = y.sum(1)
            t = np.divide(y @ self.V**2, 2 * number, out=np.ones(len(number)), where=number > 0)            # [T0]
            q = width(self.limits)[np.searchsorted(self.limits, t)]
            wide = (q**0.5 - q**-0.5) * t
            for k in range(N):
                part = np.clip((top[k] - t) / wide + 0.5, 0, 1) - np.clip((low[k] - t) / wide + 0.5, 0, 1)
                em[k] += part[:, None] * y
        for k in range(N - 1):                      # atoms at speeds that their group does not have: to the next group that has them
            b = self.slices[k].stop
            em[k + 1][:, b:] += em[k][:, b:]
            em[k][:, b:] = 0
        for k in range(N - 1, 0, -1):
            a = self.slices[k].start
            em[k - 1][:, :a] += em[k][:, :a]
            em[k][:, :a] = 0
        self.em = em

    def stuck(self):
        """D that stick per panel [1/(m s)]: two make one D2"""
        return self.sticking * self.n0 * self.parts[0].v0

    def mix(self, state, hits):
        """After a round (group 0 of the D2, then all others): Anderson mixing of the whole state, D2 and D, instead of going on with it as it is. state: (n, u, T, dev, flux) of the D2 groups, hits: what they
        bring to the panels; both changed in place. Mixed are the conserved moments, so sums stay sums. Not in cells where it would give a density or temperature that makes no sense."""
        if not self.mixing_on:
            return
        w = np.sqrt(self.mesh.area / self.mesh.area.sum())
        gases = ((M_D2, state), (M_D, (self.n, self.u, self.T, self.dev, self.heat)))
        if self.before is None:
            self.unit = [max((x[0].sum(0) @ w**2), 1e-300) for _, x in gases]          # the same in every round, else a change of the total amount does not show
        total = self.unit
        v0 = [np.sqrt(2 * K_B * self.T0 / m) for m, _ in gases]

        def pack():
            out = []
            for (m, (n, u, T, dev, heat)), t, v in zip(gases, total, v0):
                d = n / t * w
                e = K_B * T / m / v**2 + (u**2).sum(-1) / 3 / v**2
                out += [d.ravel(), d.ravel() * e.ravel(), *((d[..., None] * y).ravel() for y in (u / v, dev / v**2, heat / v**3))]
            return np.concatenate([*out, hits.ravel(), self.em.ravel(), self.sticking])

        if self.before is None:
            self.before = pack()
            return
        g = pack()
        y = self.mixing(self.before, g)
        a, new = 0, []
        for (m, (n, *_)), t, v in zip(gases, total, v0):
            N, K = n.shape
            parts = []
            for shape in ((N, K), (N, K), (N, K, 2), (N, K, 3), (N, K, 2)):
                size = int(np.prod(shape))
                parts.append(y[a:a + size].reshape(shape))
                a += size
            d, e, u, dev, heat = parts
            some = n > 1e-10 * t                        # the others hardly count: as they are
            safe = np.where(some & (d != 0), d, 1.0)
            u = u / safe[..., None]
            T = e / safe - (u**2).sum(-1) / 3
            ratio = T * m * v**2 / K_B
            some &= (d > 0) & (d / w * t < 10 * n) & (ratio > 0.02 * self.T0)
            new.append((some, d / w * t, u * v, ratio, dev / safe[..., None] * v**2, heat / safe[..., None] * v**3))
        for (_, old), (some, *x) in zip(gases, new):
            for o, z in zip(old, x):
                o[some] = z[some]
        for o in (hits, self.em, self.sticking):
            o[...] = np.maximum(y[a:a + o.size].reshape(o.shape), 0)
            a += o.size
        self.before = pack()

    def caught(self):
        return sum((x[1] for x in self.wall if x is not None), np.zeros(self.mesh.B)) * self.n0 * self.parts[0].v0

    def inflow(self):
        return sum(g.inflow for g in self.parts) * self.n0 * self.parts[0].v0

    def result(self):
        """As Gas.solve: fields of all groups together, and what happens at the walls."""
        g, mesh, w = self.parts[0], self.mesh, self.mesh.area
        rate, half = self.n0 * g.v0, 0.5 * M_D * g.v0**2
        come = np.zeros((mesh.B, len(self.V)))
        for x, sl in zip(self.wall, self.slices):
            if x is not None:
                come[:, sl] += x[0]
        n = self.n.sum(0)
        u = np.divide((self.n[..., None] * self.u).sum(0), n[:, None], out=np.zeros((mesh.K, 2)), where=n[:, None] > 0)
        T = np.divide((self.n * (self.T + M_D / (3 * K_B) * ((self.u - u)**2).sum(-1))).sum(0), n, out=np.full(mesh.K, self.T0), where=n > 0)
        lost, made = (self.loss * self.n) @ w, self.made[0] @ w
        inflow = np.array([p.inflow.sum() for p in self.parts]) * rate + self.em.sum((1, 2)) * rate
        out = np.array([0.0 if x is None else x[0].sum() for x in self.wall]) * rate
        through = inflow + made
        return {"n": n, "u": u, "T": T, "groups": self.n.copy(), "arrive": come.sum(1) * rate, "emitted": self.reflected.sum(1) * rate, "caught": self.caught(), "stuck": self.stuck(), "inflow": self.inflow(),
                "energy_arrive": (come * self.V**2).sum(1) * rate * half, "energy_emitted": (self.reflected * self.V**2).sum(1) * rate * half,
                "energy_in": sum(np.einsum("bd,bdj->b", p.into, p.gate * (p.q * p.c * p.v2)) for p in self.parts) * rate * half,
                "spectrum": come * rate, "speed": self.V * g.v0, "energy_eV": 0.5 * M_D * (g.v0 * self.V)**2 / 1.602176634e-19, "cut_off": self.cut.copy(),
                "group_balance": np.where(through > 1e-6 * through.sum(), (inflow + made - lost - out) / np.maximum(through, 1e-300), np.nan)}

    def exchanged(self):
        """momentum per metre [N/m, two directions] and energy [W/m] that the D gain in all collisions, from the last collide"""
        w = self.mesh.area
        return M_D * w @ (self.made[1].sum(0) - ((self.loss * self.n)[..., None] * self.u).sum(0)), \
            0.5 * M_D * w @ (self.made[2][..., [0, 2, 3]].sum((0, 2)) - (self.loss * self.n * (3 * K_B * self.T / M_D + (self.u**2).sum(-1))).sum(0))
