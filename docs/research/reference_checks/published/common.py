"""Shared by the comparisons with published solutions: meshes made of rectangles that can be refined evenly, fields at any point, extrapolation in the mesh size.
Lengths are in units of the size of the case and stay numerically the same in metres; the density follows from the rarefaction."""
import sys
from contextlib import contextmanager
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from collisions import dvm, gas, groups  # noqa: E402
from radiosity.constants import K_B, M_D2  # noqa: E402
from radiosity.mesh import panels_from_segments  # noqa: E402

RATE, T1 = dvm.RATE_EIRENE, 300.0
V1 = np.sqrt(2 * K_B * T1 / M_D2)
MODELS = {"BGK": dict(prandtl=1.0), "Shakhov": dict(prandtl=2 / 3), "ES-BGK": dict(prandtl=2 / 3, es=True)}


GROUPS = {"groups": True, "groups Shakhov": False}             # temperature groups: how the cold group collides with itself, es=True (ES-BGK, the default of groups.solve) or False (Shakhov)


@contextmanager
def molecules(omega):
    """For tests with the gas of a paper: collisions/groups.py gives hot groups the cross section of real D2; here that of a gas with viscosity ~ T^omega, equal to law(omega).
    Q ~ g^(1 - 2 omega) (g: relative speed) in the same averages as in collisions/gas.py (_tables)."""
    old = gas._LT, gas._OWN, gas._LG, gas._PAIR, gas.speed_rate
    try:
        gas.speed_rate = lambda g: np.asarray(g, float)**(2 - 2 * omega)
        gas._LT, own, gas._LG, pair = gas._tables()
        a = np.log(RATE) - np.interp(np.log(T1), gas._LT, np.log(own))                  # the viscosity of law(omega) at T1
        gas._LT = np.log(np.geomspace(1, 1e7, 400))
        gas._OWN, gas._PAIR = RATE * (np.exp(gas._LT) / T1)**(1 - omega), pair + a
        yield
    finally:
        gas._LT, gas._OWN, gas._LG, gas._PAIR, gas.speed_rate = old


def whole(s):
    """A result of groups.solve with everything that dvm.solve gives for one gas: heat flux "q" and second moments "stress" of all groups together, and "x" with profiles that are linear per triangle,
    fitted to the averages of the triangles around (the groups themselves keep averages only)."""
    if "state" not in s:
        return s                                                     # no hot gas: it is the result of dvm.solve
    n, u, T, dev, heat = s["state"]
    v = K_B * T / M_D2
    N = n.sum(0)
    U = (n[..., None] * u).sum(0) / N[:, None]
    second = (n[..., None] * (dev + v[..., None] * np.array([1.0, 0, 1]) + np.stack([u[..., 0]**2, u[..., 0] * u[..., 1], u[..., 1]**2], -1))).sum(0)
    flux = (n[..., None] * (heat + u * ((u**2).sum(2) + 5 * v)[..., None] + 2 * groups.times(dev, u))).sum(0)      # sum of v v^2
    energy = (n * (3 * v + (u**2).sum(2))).sum(0)                    # sum of v^2
    p = second - N[:, None] * np.stack([U[:, 0]**2, U[:, 0] * U[:, 1], U[:, 1]**2], -1)
    q = M_D2 / 2 * (flux - U * energy[:, None] - 2 * groups.times(p, U))
    return {**s, "q": q, "stress": second, "sweeps": s["passes"]}


def linear(s, mesh, T_ref):
    """The same with "x" as fields() wants it: density, momentum, energy linear per triangle, least squares through the averages of all triangles that share a corner."""
    if "x" in s:
        return s
    v0 = np.sqrt(2 * K_B * T_ref / M_D2)
    n, u = s["n"], s["u"] / v0
    F = np.column_stack([n, n[:, None] * u, n * (s["T"] / T_ref - 1 + 2 / 3 * (u**2).sum(1))]) / n.mean()
    tri, xy = np.asarray(mesh.tri), mesh.xy
    key = np.unique(np.round(xy / np.ptp(xy) * 1e9).astype(np.int64), axis=0, return_inverse=True)[1].reshape(-1)
    around = [[] for _ in range(key.max() + 1)]
    for k, t in enumerate(key[tri]):
        for c in t:
            around[c].append(k)
    mid, x = xy[tri].mean(1), np.zeros((mesh.K, 3, 6))
    for k in range(mesh.K):
        near = np.unique(np.concatenate([around[c] for c in key[tri[k]]]))
        near = near[near != k]
        slope = np.linalg.lstsq(mid[near] - mid[k], F[near] - F[k], rcond=1e-6)[0]
        x[k, :, :4] = F[k] + (xy[tri[k]] - mid[k]) @ slope
    return {**s, "x": x.ravel()}


def solve_groups(model, gates, omega, tol=1e-5, **kw):
    """groups.solve for the gas of a paper (viscosity ~ T^omega), with all fields of the whole gas. model: a name in GROUPS."""
    with molecules(omega):
        return whole(groups.solve(None, None, gates, rate=law(omega), es=GROUPS[model], tol=tol, **kw))


def diffuse(solve, gates, T, mesh, target, goal=1e-4, rounds=40):
    """Hot diffuse walls for the groups, for which everything that a wall sends back is cold gas: every panel (gates: label -> index) is a gate that takes all and sends in gas of the temperature T.
    solve(gates, start) -> solution. The density of each is iterated until as much comes out as goes in (Anderson acceleration, as the lid in lid_cavity.py), all together until the mean density is target."""
    names, length = list(gates), mesh.panels["length"][list(gates.values())]
    z, s, Z, G = np.ones(len(names)), None, [], []
    for it in range(rounds):
        s = solve({k: {"n": target * a, "T": T} for k, a in zip(names, z)}, s)
        out = np.array([s["fractions"][k] for k in names]) * s["inflow"]
        mean = np.average(s["n"], weights=mesh.area) / target
        new = z * out / (z * length * s["inflow"] / (z * length).sum()) / mean
        err = float(np.abs(new / z - 1).max())
        if err < goal:
            break
        Z, G = [*Z, z][-6:], [*G, new][-6:]
        if len(Z) > 1:
            F = np.array(G) - np.array(Z)
            new = G[-1] - np.linalg.lstsq((F[1:] - F[:-1]).T, F[-1], rcond=1e-10)[0] @ (np.array(G)[1:] - np.array(G)[:-1])
        z = np.maximum(new, .2 * z)
    return dict(s=s, target=target, mean=mean, rounds=it + 1, error=err)


def negative(s):
    """Shakhov's model can make a negative number of molecules. Share of the molecules after collisions in group 0 (or the one gas) that is negative: largest of all triangles, and mean over the gas."""
    s = s.get("cold", s)
    a = np.linalg.norm(s["q"], axis=1) / 3 / (s["n"] * K_B * s["T"] * np.sqrt(K_B * s["T"] / M_D2))                 # (1 - Pr) q / (p sqrt(k T / m))
    c, x = np.linspace(0, 12, 1201)[1:], np.linspace(-1, 1, 201)                                                 # speed, cosine to the heat flux
    f = np.maximum(-(1 + np.geomspace(1e-3, 100, 60)[:, None, None] / 5 * c[:, None] * x * (c[:, None]**2 - 5)), 0)
    share = np.trapz((np.trapz(f, x, axis=2) / 2) * c**2 * np.exp(-c**2 / 2), c, axis=1) * np.sqrt(2 / np.pi)
    y = np.interp(a, np.geomspace(1e-3, 100, 60), share)
    return round(100 * float(y.max()), 3), round(100 * float(np.average(y, weights=s["n"] * s["mesh"].area)), 3)


def density(delta, size=1.0):
    """[m^-3] for delta = size p / (viscosity(T1) v1): p = n k T1, rate = p / (n viscosity)."""
    return delta * V1 / (RATE * size)


def law(omega):
    """Collision rate per density for viscosity ~ T^omega: hard spheres 0.5, EIRENE's constant 1. The same at T1 for all."""
    return RATE if omega == 1 else (lambda T: RATE * (np.asarray(T) / T1)**(1 - omega))


def law_eirene(omega, T_unit):
    """EIRENE's collisions in the gas of a paper: its rate is higher than that of real D2 by a factor that depends on the temperature (1.38 at 300 K, 1.12 at 600 K, 1 at 800 K); the same factor on law(omega).
    T_unit [K]: real temperature that T1 stands for in this case."""
    return lambda T: law(omega)(T) * gas.rate_eirene(np.asarray(T) * T_unit / T1) / gas.rate_d2(np.asarray(T) * T_unit / T1) if omega != 1 else RATE * gas.rate_eirene(np.asarray(T) * T_unit / T1) / gas.rate_d2(np.asarray(T) * T_unit / T1)


def line(a, b, n, left=1.0, right=1.0):
    """n cells from a to b, the last cell on a side with left (right) < 1 smaller than the middle one by about that factor: smooth, so halving all cells halves them everywhere."""
    s = np.linspace(0, 1, n + 1)
    fine = np.linspace(0, 1, 4001)
    density_ = 1 / (1 + 0 * fine) if left == right == 1 else 1 / np.minimum(left + (1 - left) * np.minimum(fine * 2, 1), right + (1 - right) * np.minimum((1 - fine) * 2, 1))
    grown = np.concatenate([[0], np.cumsum((density_[1:] + density_[:-1]) / 2)])
    return a + (b - a) * np.interp(s, grown / grown[-1], fine)


def steady(solve, start=None, steps=(.1, .2, .35, .6, .8, 1)):
    """solve(part, start) -> solution with the inflow density times part. From start; when Newton's method does not get there in one go, from thin gas in steps."""
    if start is not None or steps[0] == 1:
        try:
            return solve(1, start)
        except RuntimeError:
            pass
    s = None
    for part in steps:
        s = solve(part, s)
    return s


def join(*parts):
    return np.concatenate([parts[0], *[p[1:] for p in parts[1:]]])


class Grid:
    """Cells of the grid xs x ys inside the domain, each cut into two triangles. inside(x, y) -> bool for cell centres;
    name(x, y, nx, ny) -> (label, segment) for a boundary face with that centre and outward normal."""

    def __init__(self, xs, ys, inside, name, D):
        self.xs, self.ys = xs, ys
        nx, ny = len(xs) - 1, len(ys) - 1
        xc, yc = (xs[1:] + xs[:-1]) / 2, (ys[1:] + ys[:-1]) / 2
        self.mask = np.array([[bool(inside(x, y)) for x in xc] for y in yc])
        number = -np.ones((ny + 1, nx + 1), int)
        for j, i in zip(*np.nonzero(self.mask)):
            number[j:j + 2, i:i + 2] = 0
        number[number == 0] = np.arange((number == 0).sum())
        jj, ii = np.nonzero(number >= 0)
        nodes = np.empty((number.max() + 1, 2))
        nodes[number[jj, ii]] = np.column_stack([xs[ii], ys[jj]])
        tri, self.first = [], -np.ones((ny, nx), int)
        p0, p1, lab, seg = [], [], [], []
        for j, i in zip(*np.nonzero(self.mask)):
            a, b, c, d = number[j, i], number[j, i + 1], number[j + 1, i + 1], number[j + 1, i]
            self.first[j, i] = len(tri)
            tri += [[a, b, c], [a, c, d]] if (i + j) % 2 == 0 else [[a, b, d], [b, c, d]]
            for u, v, dj, di in ((a, b, -1, 0), (b, c, 0, 1), (c, d, 1, 0), (d, a, 0, -1)):
                J, I = j + dj, i + di
                if 0 <= J < ny and 0 <= I < nx and self.mask[J, I]:
                    continue
                m = (nodes[u] + nodes[v]) / 2
                l, s = name(m[0], m[1], di, dj)
                p0.append(nodes[u]); p1.append(nodes[v]); lab.append(l); seg.append(s)
        self.mesh = dvm.Mesh(nodes, tri, panels_from_segments(p0, p1, lab, seg), D)

    def fields(self, s, x, y, T_ref):
        """n [m^-3], ux, uy [m/s], T [K] of solution s at the points x, y (linear in every triangle, as the solver has it). T_ref: reference temperature of the solver."""
        x, y = np.asarray(x, float), np.asarray(y, float)
        i = np.clip(np.searchsorted(self.xs, x, "right") - 1, 0, len(self.xs) - 2)
        j = np.clip(np.searchsorted(self.ys, y, "right") - 1, 0, len(self.ys) - 2)
        a, b = (x - self.xs[i]) / (self.xs[i + 1] - self.xs[i]), (y - self.ys[j]) / (self.ys[j + 1] - self.ys[j])
        up = np.where((i + j) % 2 == 0, b > a, a + b > 1)
        k = self.first[j, i] + up
        out = self.first[j, i] < 0
        t = self.mesh.xy[self.mesh.tri[k]]                     # corners in the order of the solver
        d = (t[..., 1, 0] - t[..., 0, 0]) * (t[..., 2, 1] - t[..., 0, 1]) - (t[..., 2, 0] - t[..., 0, 0]) * (t[..., 1, 1] - t[..., 0, 1])
        l1 = ((x - t[..., 0, 0]) * (t[..., 2, 1] - t[..., 0, 1]) - (t[..., 2, 0] - t[..., 0, 0]) * (y - t[..., 0, 1])) / d
        l2 = ((t[..., 1, 0] - t[..., 0, 0]) * (y - t[..., 0, 1]) - (x - t[..., 0, 0]) * (t[..., 1, 1] - t[..., 0, 1])) / d
        w = np.stack([1 - l1 - l2, l1, l2], -1)
        m = s["x"][:18 * self.mesh.K].reshape(-1, 3, 6)
        q = (m[k] * w[..., None]).sum(-2)
        n0 = s["n"].sum() / m[..., 0].mean(1).sum()
        u = q[..., 1:3] / q[..., :1]
        v0 = np.sqrt(2 * K_B * T_ref / M_D2)
        T = T_ref * (1 + q[..., 3] / q[..., 0] - 2 / 3 * (u**2).sum(-1))
        return [np.where(out, np.nan, z) for z in (q[..., 0] * n0, u[..., 0] * v0, u[..., 1] * v0, T)]

    def averages(self, s, x, y, dx, dy, T_ref, m=4):
        """The same, averaged over cells with centre x, y and size dx, dy: velocity and temperature from averaged density, momentum and energy."""
        g = (np.arange(m) + .5) / m - .5
        X, Y = np.asarray(x)[..., None, None] + np.multiply.outer(dx, g)[..., None, :], np.asarray(y)[..., None, None] + np.multiply.outer(dy, g)[..., :, None]
        n, ux, uy, T = self.fields(s, *np.broadcast_arrays(X, Y), T_ref)
        N, c = n.mean((-1, -2)), M_D2 / (3 * K_B)
        U, V = (n * ux).mean((-1, -2)) / N, (n * uy).mean((-1, -2)) / N
        return N, U, V, (n * (T + c * (ux**2 + uy**2))).mean((-1, -2)) / N - c * (U**2 + V**2)


def reference_temperature(panels, T_panel):
    """What dvm.solve takes as reference temperature: mean over the surfaces that emit."""
    e = np.isfinite(T_panel)
    return float(np.average(T_panel[e], weights=panels["length"][e]))


def limit(h, v):
    """(value at h -> 0, observed order, uncertainty) from the three finest meshes; the uncertainty is the distance from the finest value to the limit.
    When the values do not settle monotonically: finest value, nan, spread of the three."""
    order = np.argsort(h)[:3]
    (h1, h2, h3), (v1, v2, v3) = np.asarray(h, float)[order], np.asarray(v, float)[order]
    if (v3 - v2) * (v2 - v1) <= 0 or v2 == v1:
        return v1, np.nan, max(abs(v1 - v2), abs(v1 - v3))
    ratio = (v3 - v2) / (v2 - v1)
    f = lambda p: (h3**p - h2**p) / (h2**p - h1**p) - ratio
    ps = np.linspace(.2, 6, 581)
    p = ps[np.argmin(np.abs([f(p) for p in ps]))]
    p_use = min(max(p, .5), 3.0)                      # no more credit than third order
    v0 = v1 + (v1 - v2) * h1**p_use / (h2**p_use - h1**p_use)
    return v0, p, abs(v0 - v1)
