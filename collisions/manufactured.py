"""Cases with a known exact answer for dvm.solve: the method of manufactured solutions (Salari & Knupp 2000; Pautz 2001 for transport codes).

Choose a distribution f(x, v), put it into  v . grad f = C(f) + S  and compute the source S. Solved with that S and with f as incoming gas, the solver must
return f. Here f is a sum of Maxwellians whose density, flow and temperature vary in space, as in Rossmanith & Sar (arXiv 2509.21832, eq. 215) for ES-BGK.
Units as in the solver: velocity / v0, density / n0, temperature / T0; g and h are f and c_z^2 f integrated over c_z. Derivatives along a direction by a complex step: exact to rounding.
As Pautz warns, the source is integrated with the hat functions of the elements, not just evaluated at the corners. Directions and speeds are points in the solver, not
averages over an interval, so there the source is evaluated at the same points.
"""
from functools import lru_cache

import numpy as np

from collisions import dvm
from radiosity.constants import K_B, M_D2
from radiosity.mesh import panels_from_segments
from scipy.special import erf

# seven points, exact for polynomials up to degree 5: barycentric coordinates and weights
_r, _a, _b = 15**0.5, (6 - 15**0.5) / 21, (6 + 15**0.5) / 21
POINTS = np.array([[1 / 3] * 3] + [p for a in (_a, _b) for p in ([1 - 2 * a, a, a], [a, 1 - 2 * a, a], [a, a, 1 - 2 * a])])
WEIGHTS = np.array([0.225] + [(155 - _r) / 1200] * 3 + [(155 + _r) / 1200] * 3)
_GX, _GW = np.polynomial.legendre.leggauss(3)
_GX, _GW = (_GX + 1) / 2, _GW / 2


class Mixture:
    """Sum of Maxwellians; parts: functions of (x, y) [m] that give density, flow x, flow y and temperature. They must accept complex x and y."""

    def __init__(self, *parts):
        self.parts = parts

    def f(self, x, y, ex, ey, c, ref):
        """g and h times exp(ref c^2), arrays (points, speeds)"""
        g = h = 0
        for part in self.parts:
            a, U, V, T = (np.asarray(v)[..., None] for v in np.broadcast_arrays(*part(x, y)))
            new = a / T * np.exp(ref * c**2 - ((c * ex - U)**2 + (c * ey - V)**2) / T)
            g, h = g + new, h + T / 2 * new
        return g, h

    def moments(self, x, y):
        """n, u (.., 2), T, second (.., 3): mean of C_x^2, C_x C_y, C_y^2 times n, Q (.., 2): int C C^2 f, with C relative to the flow"""
        a, U, V, T = (np.stack(v) for v in zip(*(np.broadcast_arrays(*p(x, y)) for p in self.parts)))
        n = a.sum(0)
        ux, uy = (a * U).sum(0) / n, (a * V).sum(0) / n
        X, Y = U - ux, V - uy
        w2 = X**2 + Y**2
        second = np.stack([(a * (T / 2 + X**2)).sum(0), (a * X * Y).sum(0), (a * (T / 2 + Y**2)).sum(0)], -1)
        Q = np.stack([(a * X * (w2 + 2.5 * T)).sum(0), (a * Y * (w2 + 2.5 * T)).sum(0)], -1)
        return n, np.stack([ux, uy], -1), (a * (T + 2 / 3 * w2)).sum(0) / n, second, Q

    def arriving(self, x, y, nx, ny):
        """Molecules per area and time through a surface with normal (nx, ny), in the direction of the normal"""
        J = 0
        for part in self.parts:
            a, U, V, T = part(x, y)
            s = (U * nx + V * ny) / np.sqrt(T)
            J = J + a * np.sqrt(T) / (2 * np.sqrt(np.pi)) * (np.exp(-s**2) + np.sqrt(np.pi) * s * (1 + erf(s)))
        return J


def target(moments, ex, ey, c, ref, prandtl=1.0, es=False):
    """The distribution to which BGK, Shakhov or ES-BGK relaxes, as g and h times exp(ref c^2); written down apart from dgsweep.c, from the published formulas."""
    n, u, T, second, Q = moments
    X, Y = c * ex - u[..., :1], c * ey - u[..., 1:]
    n, T = n[..., None], T[..., None]
    if es:
        b = 1 - 1 / prandtl
        xx, xy, yy = (T / prandtl * d + b * 2 * second[..., i, None] / n for i, d in enumerate((1, 0, 1)))       # 2 <C C> = T for a Maxwellian
        zz = T / prandtl + b * (3 * T - 2 * (second[..., 0, None] + second[..., 2, None]) / n)
        det = xx * yy - xy**2
        g = n / np.sqrt(det) * np.exp(ref * c**2 - (yy * X**2 - 2 * xy * X * Y + xx * Y**2) / det)
        return g, zz / 2 * g
    C2 = (X**2 + Y**2) / T
    g = n / T * np.exp(ref * c**2 - C2)
    s = 0.8 * (1 - prandtl) / (n * T**2) * (X * Q[..., :1] + Y * Q[..., 1:])
    return g * (1 + s * (C2 - 2)), T / 2 * g * (1 + s * (C2 - 1))


def relaxation(chosen, prandtl=1.0, es=False):
    """Collision term of the solver for the chosen solution, as function of (x, y, n0, T0, rate); rate: number or function of T, as in dvm.solve.
    That returns a function (ex, ey, c, ref) -> change of g and h by collisions, in units of n0 v0 per length."""
    def at(x, y, n0, T0, rate):
        mom = chosen.moments(x, y)
        sig = ((rate(T0 * mom[2]) if callable(rate) else rate) * n0 * mom[0] / np.sqrt(2 * K_B * T0 / M_D2) * (prandtl if es else 1))[..., None]

        def collide(ex, ey, c, ref):
            (G, H), (g, h) = target(mom, ex, ey, c, ref, prandtl, es), chosen.f(x, y, ex, ey, c, ref)
            return sig * (G - g), sig * (H - h)
        return collide
    return at


def imposed(chosen, collisions, walls=()):
    """The argument imposed of dvm.solve. collisions: relaxation(...) or another collision term with the same form. walls: segments that send gas back as in the solver
    (diffuse, all of it), at the temperature T0; there only the difference with the chosen solution is imposed. All other panels get the chosen solution itself."""
    def make(mesh, c, ref, n0, T0, rate):
        X = np.einsum("qi,kix->kqx", POINTS, mesh.xy[mesh.tri])
        x, y = X.reshape(-1, 2).T
        weight, collide, step = mesh.area[:, None, None] * WEIGHTS[:, None] * POINTS, collisions(x, y, n0, T0, rate), 1e-30
        load = np.empty((mesh.ND, mesh.K, 3, 2, len(c)))
        for d, (ex, ey) in enumerate(zip(mesh.ex, mesh.ey)):
            far = chosen.f(x + 1j * step * ex, y + 1j * step * ey, ex, ey, c, ref)
            for j, (F, C) in enumerate(zip(far, collide(ex, ey, c, ref))):
                load[d, :, :, j] = np.einsum("kqi,kqs->kis", weight, (F.imag / step - C / c).reshape(mesh.K, -1, len(c)))
        P = mesh.panels
        X = P["p0"][:, None] + _GX[:, None] * (P["p1"] - P["p0"])[:, None]
        given = ~np.isin(P["segment"], walls)
        out = np.repeat(-P["normal"], 3, 0)                     # the panel normal points into the gas
        x, y = X.reshape(-1, 2).T
        back, wall = np.zeros(len(x)), np.repeat(~given, 3)
        if wall.any():
            back[wall] = 2 * np.sqrt(np.pi) * chosen.arriving(x[wall], y[wall], *out[wall].T)
        back = back[:, None] * np.exp((ref - 1) * c**2)
        # best linear profile along the panel, values at its two ends
        fit = np.stack([_GW * (4 - 6 * _GX), _GW * (6 * _GX - 2)])
        ends = np.empty((mesh.B, mesh.ND, 2, 2, len(c)))
        for d, (ex, ey) in enumerate(zip(mesh.ex, mesh.ey)):
            g, h = chosen.f(x, y, ex, ey, c, ref)
            for j, F in enumerate((g - back, h - back / 2)):
                ends[:, d, :, j] = np.einsum("eq,bqs->bes", fit, F.reshape(mesh.B, 3, -1))
        return load, ends, given
    return make


def refine(nodes, triangles, panels, times=1):
    """Every triangle in four, every panel in two."""
    for _ in range(times):
        tri = np.asarray(triangles)
        edges = np.sort(tri[:, [[0, 1], [1, 2], [2, 0]]], -1).reshape(-1, 2)
        pairs, where = np.unique(edges, axis=0, return_inverse=True)
        m = len(nodes) + where.reshape(-1, 3)
        nodes = np.concatenate([nodes, nodes[pairs].mean(1)])
        a, b, c = tri.T
        triangles = np.concatenate([np.stack(t, 1) for t in ((a, m[:, 0], m[:, 2]), (m[:, 0], b, m[:, 1]), (m[:, 2], m[:, 1], c), (m[:, 0], m[:, 1], m[:, 2]))])
        half = (panels["p0"] + panels["p1"]) / 2
        double = lambda p, q: np.stack([p, q], 1).reshape(-1, 2)
        panels = panels_from_segments(double(panels["p0"], half), double(half, panels["p1"]), np.repeat(panels["label"], 2), np.repeat(panels["segment"], 2))
    return nodes, triangles, panels


def errors(s, chosen, n0, T0, scale=None):
    """Computed minus chosen fields of a result s of dvm.solve, in the units of the solver, as {field: (rms, largest)}. n, ux, uy, T with their linear profile inside the triangles, at
    seven points in each; "mean n" ... "mean T", stress and heat flux (Q: int C C^2 f) as averages per triangle, as dvm.solve returns them.
    Density, temperature and flow relative to their mean (flow: to sqrt(mean T)); stress and Q relative to n T and n T^1.5."""
    mesh, v0 = s["mesh"], np.sqrt(2 * K_B * T0 / M_D2)
    w = mesh.area[:, None] * WEIGHTS / mesh.area.sum()
    x, y = np.moveaxis(np.einsum("qi,kix->kqx", POINTS, mesh.xy[mesh.tri]), -1, 0)
    n, u, T, second, Q = chosen.moments(x, y)
    N, Tm = (w * n).sum(), (w * n * T).sum() / (w * n).sum()
    size = lambda e, W: (float(np.sqrt((W * e**2).sum())), float(np.abs(e).max()))
    m = np.einsum("qi,kij->kqj", POINTS, s["x"][:18 * mesh.K].reshape(mesh.K, 3, 6))
    uh = m[..., 1:3] / m[..., :1]
    Th = 1 + m[..., 3] / m[..., 0] - 2 / 3 * (uh**2).sum(-1)
    out = {"n": size((m[..., 0] - n) / N, w), "ux": size((uh - u)[..., 0] / Tm**0.5, w), "uy": size((uh - u)[..., 1] / Tm**0.5, w), "T": size((Th - T) / Tm, w)}
    A, mean = mesh.area / mesh.area.sum(), lambda f: np.einsum("q,kq...->k...", WEIGHTS, f)
    na, ua = mean(n), mean(n[..., None] * u) / mean(n)[:, None]
    Ta = mean(n * (T + 2 / 3 * (u**2).sum(-1))) / na - 2 / 3 * (ua**2).sum(-1)
    raw = second + n[..., None] * np.stack([u[..., 0]**2, u[..., 0] * u[..., 1], u[..., 1]**2], -1)
    e = {"mean n": (s["n"] / n0 - na) / N, "mean ux": (s["u"][:, 0] / v0 - ua[:, 0]) / Tm**0.5, "mean uy": (s["u"][:, 1] / v0 - ua[:, 1]) / Tm**0.5, "mean T": (s["T"] / T0 - Ta) / Tm}
    for i, k in enumerate(("Pxx", "Pxy", "Pyy")):
        e[k] = (s["stress"][:, i] / (n0 * v0**2) - mean(raw[..., i])) / (N * Tm)
    for i, k in enumerate(("Qx", "Qy")):
        e[k] = (2 * s["q"][:, i] / (n0 * M_D2 * v0**3) - mean(Q[..., i])) / (N * Tm**1.5)
    return {**out, **{k: size(v, A) for k, v in e.items()}}


def two_streams(L):
    """The first chosen solution, fixed on 2026-12-26 before any error was seen: two gases that stream through each other, everything varies with order one over the size L [m]."""
    p = np.pi / L
    return Mixture(lambda x, y: (1 + 0.5 * np.sin(p * x) * np.cos(p * y), 0.6 + 0.2 * y / L, 0.3 * x / L, 1 + 0.3 * x / L),
                   lambda x, y: (0.6 + 0.4 * np.cos(p * (x - y)), -0.3 + 0 * x, 0.2 - 0.5 * x / L, 2 - 0.8 * y / L))


def square(L=1.0):
    """Geometry of a square with four walls, in the form of radiosity.geometry"""
    return {"corners": np.array([[0, 0], [L, 0], [L, L], [0, L]], float), "edge_segment": ["bottom", "right", "top", "left"], "roles": {k: "wall" for k in ("bottom", "right", "top", "left")}}


def solve(chosen, mesh, Kn, L, *, prandtl=1.0, es=False, walls=(), collisions=None, T0=300.0, n0=1e19, S=16, T_max=2.5, **kw):
    """dvm.solve for a chosen solution. Kn = v0 / (collision rate at density n0) / L, v0 = sqrt(2 k T0 / m). T_max: in units of T0; sets the speed points."""
    rate = np.sqrt(2 * K_B * T0 / M_D2) / (Kn * L * n0)
    collisions = collisions or relaxation(chosen, prandtl, es)
    return dvm.solve(None, None, {"scale": {"n": n0, "T": T0}}, mesh=mesh, D=mesh.ND // 2, rate=rate, prandtl=prandtl, es=es, S=S, T_max=T_max * T0, T_wall=T0,
                     imposed=imposed(chosen, collisions, walls), **kw)


# Second part: the collision integral of the Boltzmann equation instead of our models, for Maxwell molecules that scatter evenly in all directions.
# Q(f,f) = K (G - n f), K = 2 x the BGK rate: then stress decays at the rate of BGK, Shakhov and ES-BGK (same viscosity), and heat flux at 2/3 of it.

@lru_cache(64)
def _transform(one, two, V, above, below):
    """Fourier transform of what gain returns, on directions alpha and lengths rho of k in the plane, times the quadrature weight; V: largest speed asked for."""
    (Ux, Uy, Ti), (Wx, Wy, Tj) = one, two
    low, V = min(Ti, Tj), V + np.hypot(max(abs(Ux), abs(Wx)), max(abs(Uy), abs(Wy)))
    top = np.sqrt(4 * 38 / low)
    x, w = np.polynomial.legendre.leggauss(int(24 + 0.75 * top * V))
    rho, weight = top * (x + 1) / 2, top * w / 2
    A = 2 * int(12 + 0.6 * top * V)
    alpha = 2 * np.pi * np.arange(A) / A
    slip = np.hypot(Ux - Wx, Uy - Wy)
    x, w = np.polynomial.legendre.leggauss(int(24 + 0.5 * top * slip + 6 * abs(Ti - Tj) / low))
    s, share = above + (below - above) * (x + 1) / 2, (below - above) * w / 2
    B = 2 * int(12 + 0.5 * top * slip)                                                      # directions w around k
    beta = 2 * np.pi * np.arange(B) / B
    mu, side = (2 * s - 1)[:, None], (2 * np.sqrt(s * (1 - s)))[:, None]
    wz = side * np.sin(beta)
    back = np.empty((2, A, len(rho)), complex)
    for i, a in enumerate(alpha):
        kx, ky = np.cos(a), np.sin(a)
        wD = (mu * kx - side * np.cos(beta) * ky) * (Ux - Wx) + (mu * ky + side * np.cos(beta) * kx) * (Uy - Wy)       # w . (U1 - U2)
        along = kx * (Ux - Wx) + ky * (Uy - Wy)
        for r, k in enumerate(rho):
            E = np.exp(-0.5j * k * wD - k**2 / 8 * (Ti + Tj + mu * (Ti - Tj))) * share[:, None] / B
            back[0, i, r] = E.sum()
            # minus the second derivative with respect to k_z at k_z = 0; w turns along with k, so that s keeps its value (needed when only a part of s is asked for)
            back[1, i, r] = (E * ((wz * along / 2)**2 + 0.5j * (wD - mu * along) / k + (Ti + Tj + mu * (Ti - Tj)) / 4)).sum()
        back[:, i] *= np.exp(-0.5j * rho * (kx * (Ux + Wx) + ky * (Uy + Wy))) * weight * rho * 2 * np.pi / A
    return alpha, rho, back


def gain(one, two, vx, vy, above=0.0, below=1.0):
    """What collisions between molecules of two Maxwellians (density 1; flow x, y and temperature) make: G integrated over v_z with weight 1 and v_z^2, times pi, at velocities
    vx, vy. From the Fourier form (Bobylev): F[G](k) = mean over directions w of F1(k+) F2(k-), k+- = (k +- |k| w) / 2, here of two Gaussians; back by quadrature.
    above, below: only the products with this range of s = (1 + cosine between k and w) / 2 (all: 0 to 1): the same share as in collisions/groups.py."""
    alpha, rho, back = _transform(tuple(one), tuple(two), float(np.ceil(np.hypot(vx, vy).max())), above, below)
    out = np.zeros((2,) + np.shape(vx))
    for i, a in enumerate(alpha):
        phase = np.exp(1j * np.multiply.outer(np.cos(a) * vx + np.sin(a) * vy, rho))
        out += np.moveaxis((phase[..., None, :] * back[:, i]).sum(-1).real, -1, 0)
    return out / (4 * np.pi)                                                                # pi / (2 pi)^2


class Fixed(Mixture):
    """Mixture in which only the densities vary: densities, function of (x, y) that gives one per part; parts: (flow x, flow y, temperature) of each. Its collision integral is known."""

    def __init__(self, densities, *parts):
        self.densities, self.same = densities, parts
        self.parts = [lambda x, y, i=i, p=p: (densities(x, y)[i], *p) for i, p in enumerate(parts)]

    def boltzmann(self, x, y, n0, T0, rate):
        """Exact collision term, to use as collisions in solve; same form as relaxation(...)."""
        dens, K = [np.broadcast_to(d, x.shape)[:, None] for d in self.densities(x, y)], 2 * rate * n0 / np.sqrt(2 * K_B * T0 / M_D2)

        def collide(ex, ey, c, ref):
            out = [-sum(dens) * F for F in self.f(x, y, ex, ey, c, ref)]
            for i, p in enumerate(self.same):
                for j, r in enumerate(self.same[:i + 1]):
                    G = gain(p, r, c * ex, c * ey) * np.exp(ref * c**2)
                    out = [F + (1 if i == j else 2) * dens[i] * dens[j] * Gk for F, Gk in zip(out, G)]
            return K * out[0], K * out[1]
        return collide


class BKW:
    """The exact solution of Bobylev and of Krook & Wu, with density, flow, temperature and K that vary in space; form of Gamba, Haack, Hauck & Hu (arXiv 1610.00397), eq. 4.4.
    fields: function of (x, y) that gives n, flow x, flow y, T, K; 3/5 <= K <= 1 (1: Maxwellian). The same in all directions: no stress and no heat flux, only the speeds are off."""

    def __init__(self, fields):
        self.fields = fields

    @staticmethod
    def value(n, U, V, T, K, ex, ey, c, ref):
        C2, t = (c * ex - U)**2 + (c * ey - V)**2, T * K
        a, b = (5 * K - 3) / (2 * K), (1 - K) / (K**2 * T)
        M = n / t * np.exp(ref * c**2 - C2 / t)
        return M * (a + b * (C2 + t / 2)), M * t / 2 * (a + b * (C2 + 1.5 * t))

    def f(self, x, y, ex, ey, c, ref):
        return self.value(*(np.asarray(v)[..., None] for v in np.broadcast_arrays(*self.fields(x, y))), ex, ey, c, ref)

    def moments(self, x, y):
        n, U, V, T, K = np.broadcast_arrays(*self.fields(x, y))
        return n, np.stack([U, V], -1), T, np.stack([n * T / 2, 0 * n, n * T / 2], -1), np.zeros(n.shape + (2,))

    def boltzmann(self, x, y, n0, T0, rate):
        """Exact collision term, as Fixed.boltzmann: eq. 4.5 there, dK/dt = (1 - K) / 6 per collision."""
        n, U, V, T, K = (np.asarray(v)[:, None] for v in np.broadcast_arrays(*self.fields(x, y)))
        speed = 2 * rate * n0 / np.sqrt(2 * K_B * T0 / M_D2) * n * (1 - K) / 6

        def collide(ex, ey, c, ref):
            g, h = self.value(n, U, V, T, K + 1e-30j, ex, ey, c, ref)
            return speed * g.imag / 1e-30, speed * h.imag / 1e-30
        return collide


# Temperature groups (collisions/groups.py): one chosen distribution per group.

def group_terms(chosen, limits, prandtl=2 / 3, es=True):
    """The collision terms of groups.py itself at points instead of averages per triangle: list of functions, one per group, to use as collisions in imposed(...).
    The numbers that go from group to group come from groups.exchange, so this tests how they are used and transported, not exchange itself."""
    from collisions import groups

    def of(k):
        def at(x, y, n0, T0, rate):
            v0 = np.sqrt(2 * K_B * T0 / M_D2)
            N, U, T, second, Q = (np.stack(z) for z in zip(*(f.moments(x, y) for f in chosen)))
            dev = second / N[..., None] - T[..., None] / 2 * np.array([1.0, 0, 1])
            loss, num, mom, sec, third = (z[k] for z in groups.exchange(N * n0, U * v0, T * T0, limits, dev * v0**2, Q / N[..., None] * v0**3))
            u = mom / num[:, None]
            cov = sec[:, :3] / num[:, None] - np.stack([u[:, 0]**2, u[:, 0] * u[:, 1], u[:, 1]**2], 1)
            zz = sec[:, 3] / num
            t = 2 / 3 * (cov[:, 0] + cov[:, 2] + zz)                                        # k T / m x 2
            heat = third / num[:, None] - u * ((u**2).sum(1) + 1.5 * t)[:, None] - 2 * groups.times(cov, u)
            made, lost = (num / (n0 * v0))[:, None], (loss / v0)[:, None]
            u, cov, zz, t, heat = u / v0, 2 * cov / v0**2, 2 * zz / v0**2, t / v0**2, heat / v0**3
            det = cov[:, 0] * cov[:, 2] - cov[:, 1]**2
            own = relaxation(chosen[0], prandtl, es)(x, y, n0, T0, rate) if k == 0 else None

            def collide(ex, ey, c, ref):
                X, Y, T1 = c * ex - u[:, :1], c * ey - u[:, 1:], t[:, None]
                G = made / np.sqrt(det)[:, None] * np.exp(ref * c**2 - (cov[:, 2:] * X**2 - 2 * cov[:, 1:2] * X * Y + cov[:, :1] * Y**2) / det[:, None])
                C2 = (X**2 + Y**2) / T1
                S = made * 0.8 / T1**3 * (X * heat[:, :1] + Y * heat[:, 1:]) * np.exp(ref * c**2 - C2)
                g, h = chosen[k].f(x, y, ex, ey, c, ref)
                out = G + S * (C2 - 2) - lost * g, zz[:, None] / 2 * G + S * T1 / 2 * (C2 - 1) - lost * h
                return tuple(a + b for a, b in zip(out, own(ex, ey, c, ref))) if own else out
            return collide
        return at
    return [of(k) for k in range(len(chosen))]


def group_boltzmann(chosen, limits):
    """The same from the Boltzmann equation, Maxwell molecules: chosen: per group a Fixed with one part. Products of two groups go where groups.exchange sends them (by s), but with
    their exact distribution; products of a group with itself stay in it. The sum over the groups is the exact collision term."""
    parts = [f.same[0] for f in chosen]
    T = np.array([p[2] for p in parts])
    low, top = np.concatenate([[-np.inf], T[0] * limits]), np.concatenate([T[0] * limits, [np.inf]])

    def ranges(i, j, k):
        """products of i and j that reach group k: range of s, the share of the motion of i that is kept; the rule of groups.exchange"""
        from collisions import groups
        middle, gap = (T[i] + T[j]) / 2, T[i] - T[j]
        q = groups.width(limits)[np.searchsorted(limits, middle / T[0])]
        wide = (1 if gap > 0 else -1) * max(abs(gap), (q**0.5 - q**-0.5) * middle)
        return sorted(float(np.clip((e - middle) / wide + 0.5, 0, 1)) for e in (low[k], top[k]))

    def of(k):
        def at(x, y, n0, T0, rate):
            dens, K = [np.broadcast_to(f.densities(x, y)[0], x.shape)[:, None] for f in chosen], 2 * rate * n0 / np.sqrt(2 * K_B * T0 / M_D2)

            def collide(ex, ey, c, ref):
                out = [-sum(dens) * F for F in chosen[k].f(x, y, ex, ey, c, ref)]
                for i in range(len(parts)):
                    for j in range(i + 1):
                        a, b = ((0.0, 1.0) if i == k else (0.0, 0.0)) if i == j else ranges(j, i, k)
                        if b > a:                                                               # first Maxwellian: the one that keeps s
                            G = gain(parts[j], parts[i], c * ex, c * ey, a, b) * np.exp(ref * c**2)
                            out = [F + (1 if i == j else 2) * dens[i] * dens[j] * Gk for F, Gk in zip(out, G)]
                return K * out[0], K * out[1]
            return collide
        return at
    return [of(k) for k in range(len(chosen))]


def solve_groups(chosen, terms, mesh, limits, n0, T0=300.0, **kw):
    """groups.solve for one chosen distribution per group"""
    from collisions import groups
    gas = [{"n": n0, "T": T0}] + [{"n": 1e-9 * n0, "T": 1.01 * T0 * low} for low in limits]          # only sets the units and the number of groups
    return groups.solve(None, None, {"scale": gas}, mesh=mesh, D=mesh.ND // 2, limits=np.asarray(limits, float), T_wall=T0, imposed=lambda k: imposed(chosen[k], terms[k]), **kw)


class Sum:
    """Several chosen distributions together, for errors(...)"""

    def __init__(self, chosen):
        self.chosen = chosen

    def moments(self, x, y):
        N, U, T, second, Q = (np.stack(z) for z in zip(*(f.moments(x, y) for f in self.chosen)))
        n = N.sum(0)
        u = (N[..., None] * U).sum(0) / n[..., None]
        D = U - u
        t = (N * (T + 2 / 3 * (D**2).sum(-1))).sum(0) / n
        stress = (second + N[..., None] * np.stack([D[..., 0]**2, D[..., 0] * D[..., 1], D[..., 1]**2], -1)).sum(0)
        Dsec = 2 * np.stack([second[..., 0] * D[..., 0] + second[..., 1] * D[..., 1], second[..., 1] * D[..., 0] + second[..., 2] * D[..., 1]], -1)
        heat = (Q + D * (N * ((D**2).sum(-1) + 1.5 * T))[..., None] + Dsec).sum(0)
        return n, u, t, stress, heat
