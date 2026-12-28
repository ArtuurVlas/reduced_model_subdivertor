"""Ne and Ar between two plates (hard spheres, mass ratio 1.98, almost that of D and D2): shear stress, heat flux and the state of each gas at the plate, with the collisions and the sweep of
collisions/atoms.py for both gases, against the linearised Boltzmann equation: Ho, Wu, Graur, Zhang & Reese, Int. J. Heat Mass Transfer 96 (2016) 29, Tables 1-5 (open access; numbers read there).
Plates H apart, moving at -U/2 and U/2 or at T0 -+ dT/2, diffuse. delta = H p0 / (mu v0), mu: their equations A.2-A.6. P = P_xy v0 / (2 p0 U), q = q_y T0 / (p0 v0 dT), at the plate u / U and (T - T0) / dT.
Periodic along the plates. Run from the root: python3 docs/research/reference_checks/atoms_plates.py [first|products]
products: what a collision makes from collisions/products.c, sorted over 8 temperature groups around T0 and added up again (atomgroups.py), instead of atoms.Pair."""
import sys, time
import numpy as np
sys.path.insert(0, ".")
from collisions import atoms, dvm
from radiosity.constants import K_B
from radiosity.mesh import panels_from_segments
AMU = 1.66053906892e-27
M1 = 20.0 * AMU; M2 = 1.979 * M1; S1 = 2.6e-10; S2 = 1.406 * S1; T0 = 300.0; H = 0.05          # only the ratios matter
P_LBE = {.1: (.2598, .2570, .2590), 1: (.1707, .1692, .1703), 10: (.0423, .0422, .0423)}          # for a share of Ne of 0.1, 0.5, 0.9
Q_LBE = {.1: (.5450, .5607, .5462), 1: (.4128, .4252, .4146), 10: (.1381, .1424, .1397)}
AT = {.1: ((.0669, .0855), (.0509, .0659), (.0347, .0533)), 1: (( .2336, .2596), (.1928, .2171), (.1443, .2069)), 10: ((.4343, .4419), (.4003, .4093), (.3209, .4643))}    # share 0.5: u, T, -n of Ne, Ar


def mixture_viscosity(n1, n2):
    """mu1 + mu2 at T0 for densities n1, n2: equations A.2-A.6 with the omega integrals of hard spheres A.4."""
    m, n, d = (M1, M2), (n1, n2), (S1, S2)
    red = lambda a, b: m[a] * m[b] / (m[a] + m[b])
    om = lambda i, j, a, b: np.prod(range(1, j + 2)) / 8 * (1 - (1 + (-1)**i) / (2 * (i + 1))) * np.sqrt(np.pi * K_B * T0 / (2 * red(a, b))) * (d[a] + d[b])**2
    f = lambda a, b: 16 / 5 * red(a, b)**2 / (m[a] * m[b]) * n[b]
    v3 = lambda a, b: f(a, b) * (10 / 3 * om(1, 1, a, b) + m[b] / m[a] * om(2, 2, a, b))
    v4 = lambda a, b: f(a, b) * (10 / 3 * om(1, 1, a, b) - om(2, 2, a, b))
    s = [v3(a, a) - v4(a, a) + v3(a, 1 - a) for a in (0, 1)]
    return sum(n[a] * K_B * T0 * (s[1 - a] + v4(a, 1 - a)) / (s[0] * s[1] - v4(0, 1) * v4(1, 0)) for a in (0, 1))


def strip(ny, D):
    """Two columns of cells between the plates, thinner near them."""
    y = H / 2 * (1 - np.cos(np.pi * np.arange(ny + 1) / ny)) * 0.7 + 0.3 * H * np.arange(ny + 1) / ny; x = np.array([0, .25, .5]) * H
    node = lambda i, j: j * 3 + i
    xy = np.array([(a, b) for b in y for a in x]); tri = [t for j in range(ny) for i in range(2) for t in ((node(i, j), node(i + 1, j), node(i + 1, j + 1)), (node(i, j), node(i + 1, j + 1), node(i, j + 1)))]
    edge = [(node(i, 0), node(i + 1, 0), "wall") for i in range(2)] + [(node(2, j), node(2, j + 1), "right") for j in range(ny)] + [(node(i + 1, ny), node(i, ny), "wall") for i in (1, 0)] + [(node(0, j + 1), node(0, j), "left") for j in range(ny)[::-1]]
    p = panels_from_segments([xy[a] for a, _, _ in edge], [xy[b] for _, b, _ in edge], [c for *_, c in edge])
    mesh = dvm.Mesh(xy, tri, p, D); mid = (p["p0"] + p["p1"]) / 2; k = np.arange(len(edge)); lab = p["label"]
    left, right = k[lab == "left"], k[lab == "right"]
    pairs = [(a, right[np.abs(mid[right, 1] - mid[a, 1]).argmin()]) for a in left]
    return mesh, np.array(pairs), k[(lab == "wall") & (mid[:, 1] < H / 2)], k[(lab == "wall") & (mid[:, 1] > H / 2)]


class Sorted(atoms.Pair):
    def __call__(self, one, two):
        from collisions import atomgroups; from collisions.groups import limits_of
        N, K, out = 8, len(one[0]), []; own = [[np.asarray(y)[None] for y in x] for x in (one, two)]; x, r6, r8 = (y[0, 0] for y in atomgroups.meeting(self, own[0][1:3], own[1][1:3]))
        for (m, k), a, b in ((self.m, own[0], own[1]), (self.m[::-1], own[1], own[0])):
            made = atomgroups.nothing(N, K); atomgroups.products(made, m, k, (x * a[0][0] * b[0][0])[None, None], a, b, np.full(K, T0 / 11), limits_of(2., N), atomgroups.correction(m, k, r6, r8)[None, None])
            n, u, c, h = (y.sum(0) for y in made); u, c, h = u / n[:, None], c / n[:, None], h / n[:, None]; c = c - np.stack([u[:, 0]**2, u[:, 0] * u[:, 1], u[:, 1]**2, 0 * n], 1); t = c[:, [0, 2, 3]].sum(1) / 3
            cu = np.stack([c[:, 0] * u[:, 0] + c[:, 1] * u[:, 1], c[:, 1] * u[:, 0] + c[:, 2] * u[:, 1]], 1)
            out.append((x * b[0][0], u, t * m / K_B, c[:, :3] - t[:, None] * np.array([1., 0, 1]), h - u * ((u**2).sum(1) + 3 * t)[:, None] - 2 * cu))
        return out


def plates(delta, share=0.5, dU=0.0, dT=0.0, *, masses=None, cross=None, ny=16, D=24, P=4, tol=1e-7, most=20000, first=False, kind=atoms.Pair):
    """dU in units of v0 of the mixture, dT of T0. masses, cross (own 1, own 2, pair) [m^2]: other molecules than Ne and Ar, delta then with the viscosity of gas 1. first: Maxwellians instead of distributions that keep stress and heat, and BGK inside the gases, as EIRENE does."""
    m1, m2 = masses or (M1, M2); q1, q2, q12 = cross or (np.pi * S1**2, np.pi * S2**2, np.pi * (S1 + S2)**2 / 4)
    m = share * m1 + (1 - share) * m2; v0 = np.sqrt(2 * K_B * T0 / m)
    mu = mixture_viscosity(share, 1 - share) if masses is None else K_B * T0 / atoms.own_rate(lambda g: g * q1, m1)(T0)
    n0 = delta * mu * v0 / (H * K_B * T0)             # hard spheres: mu does not depend on the density
    mesh, sides, low, top = strip(ny, D); hard = lambda q: (lambda g: g * q)
    own = [atoms.own_rate(hard(q1), m1), atoms.own_rate(hard(q2), m2)]; meet = kind(m1, m2, hard(q12))
    gas = [atoms.Gas(mesh, {}, mass=k, zeta=np.zeros(mesh.B), T_low=T0 * (1 - dT / 2), T_top=T0 * (1 + dT / 2) * 1.1, P=P) for k in (m1, m2)]
    want = np.array([share, 1 - share]) * n0; at = []
    for g, k in zip(gas, (m1, m2)):                       # half Maxwellians of the plates, carrying one unit of flux with these directions and speeds
        g.n0 = n0; walls = {}
        for w, sign in ((low, -1), (top, 1)):
            t, U = T0 * (1 + sign * dT / 2) / g.T0, sign * dU / 2 * v0 / g.v0
            f = np.exp(-(g.v2 - 2 * g.c * mesh.ex[:, None] * U + U**2) / t)
            walls[sign] = (w, f, np.einsum("bd,dj->b", g.into[w], f * g.q * g.c))
        at.append(walls)
    mom = []; gin = []
    for g, k in zip(gas, want / n0):
        y = np.zeros((mesh.K, 3, 9)); y[..., 0], y[..., 3] = k, 1.5 * k * T0 / g.T0; y[..., 4] = y[..., 6] = k * T0 / g.T0 / 2; mom.append(y); gin.append(np.tile(k * (np.pi * T0 / g.T0)**-1.5 * np.exp(-g.v2 * g.T0 / T0), (mesh.B, mesh.ND, 1)))
    old = None
    for it in range(most):
        F = [g.fields(y) for g, y in zip(gas, mom)]
        after = meet(*F)
        for a, g in enumerate(gas):
            other = lambda *_: after[a][:3] + ((None, None) if first else after[a][3:])
            g.gate = gin[a]; y, out = g.sweep(np.zeros((mesh.B, g.S)), *g.collisions(mom[a], own[a], other, 1.0 if first else 2 / 3))
            flux = np.einsum("bd,bdj->b", g.leaving, out * g.q * g.c); G = np.empty_like(out)
            for w, f, unit in at[a].values(): G[w] = (flux[w] / unit)[:, None, None] * f
            G[sides[:, 0]], G[sides[:, 1]] = out[sides[:, 1]], out[sides[:, 0]]
            fix = want[a] / n0 / (np.average(y[..., 0].mean(1), weights=mesh.area)); mom[a] = y * fix; gin[a] = G * fix
        now = np.concatenate([np.concatenate([x[1].ravel() / v0, x[2] / T0 - 1, x[0] / n0]) for x in (g.fields(y) for g, y in zip(gas, mom))])
        if old is not None and np.abs(now - old).max() < tol * max(dU, dT): break
        old = now
    # averages over the height, where both do not vary
    w = mesh.area; res = {"iterations": it, "n0": n0, "v0": v0, "mesh": mesh}
    res["fields"] = F = [g.fields(y) for g, y in zip(gas, mom)]
    stress, heat = [], []
    for g, y in zip(gas, mom):
        a = y.mean(1); stress.append(a[:, 5] * n0 * g.mass * g.v0**2); heat.append(a[:, 8] / 2 * n0 * g.mass * g.v0**3)
    p0 = n0 * K_B * T0; P = sum(stress); q = sum(heat)
    if dU: res["P"] = -np.average(P, weights=w) * v0 / (2 * p0 * dU * v0)
    if dT: res["q"] = -np.average(q, weights=w) / (p0 * v0 * dT)
    # at the plates: linear profiles of the cells there, the two plates averaged
    corner = []
    for g, y, k in zip(gas, mom, want / n0):
        yy = mesh.xy[mesh.tri][..., 1]; e = lambda v: (np.mean(v[np.isclose(yy, H)]) - np.mean(v[np.isclose(yy, 0)])) / 2
        n = y[..., 0]; ux = y[..., 1] / n; T = 2 / 3 * (y[..., 3] / n - ux**2 - (y[..., 2] / n)**2) * g.T0 / T0; corner.append((e(ux) * g.v0 / v0 / dU if dU else 0, e(T) / dT if dT else 0, -e(n / k) / dT if dT else 0))
    res["plate"] = np.array(corner).T; return res


if __name__ == "__main__":
    small, first, kind = 0.05, "first" in sys.argv, Sorted if "products" in sys.argv else atoms.Pair
    for delta in (.1, 1, 10):
        for i, share in enumerate((.1, .5, .9)):
            t = time.time(); a = plates(delta, share, dU=small, first=first, kind=kind); b = plates(delta, share, dT=small, first=first, kind=kind)
            print(f"delta {delta:<4g} Ne {share}: P {a['P']:.4f} | {P_LBE[delta][i]:.4f} ({100 * (a['P'] / P_LBE[delta][i] - 1):+.1f} %)  q {b['q']:.4f} | {Q_LBE[delta][i]:.4f} ({100 * (b['q'] / Q_LBE[delta][i] - 1):+.1f} %)   {a['iterations']}, {b['iterations']} iterations, {time.time() - t:.0f} s", flush=True)
            if share == .5:
                for name, r, k in (("u", a, 0), ("T", b, 1), ("-n", b, 2)):
                    print("      at the plate, %-2s Ne %.4f | %.4f   Ar %.4f | %.4f" % (name, r["plate"][k][0], AT[delta][k][0], r["plate"][k][1], AT[delta][k][1]), flush=True)
