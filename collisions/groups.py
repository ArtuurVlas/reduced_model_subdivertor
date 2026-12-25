"""Hot molecules in cold gas, as groups of the same gas a factor RATIO apart in temperature, with collisions between every pair of groups.

A real collision shares the energy of two molecules; the rest of the gas notices nothing. BGK relaxes everything to one Maxwellian. Here group 0 is the gas around the
temperature of the walls, group k the gas around RATIO^k times the local temperature of group 0. Every group has its own density, flow, temperature and distribution.
  Pair of groups i, j: K n_i n_j collisions, K = mean of g Q(g) over their relative speeds g, Q the cross section (collisions/gas.py). Where the products go, how fast and in which
  direction is the Boltzmann equation for Maxwell molecules with isotropic scattering: see exchange. Every product goes to the group in whose range its temperature is;
  the products that reach a group form one Gaussian with their own mean velocity, velocity variance (a tensor) and heat flux.
  Inside group 0: BGK, Shakhov or ES-BGK with the measured viscosity. Inside the others: BGK.
  Whatever a wall sends back is in group 0. Without hot gas this is exactly dvm.solve.
Published parts: multigroup slowing down of fast particles (Stamnes et al. 1991), pairwise collision terms (Bobylev et al. 2018); the combination is ours (user agreed 2026-12-25).
RATIO is a resolution, not a physical number: the uniform gas converges to particle simulation as it goes to 1 (docs/research/reference_checks/hot_molecules/groups_uniform.py).
"""
import warnings

import numpy as np

from collisions import dvm
from collisions.gas import pair_rate, rate_d2, self_rate
from collisions.moc import speed_quadrature
from radiosity.constants import K_B, M_D2
from radiosity.gatesource import complete_absorbance, gate_temperatures
from radiosity.mesh import build_mesh
from radiosity.solver import panel_zeta
from radiosity.walls import panel_temperatures

HEAT = M_D2 / (3 * K_B)         # K per (m/s)^2


def exchange(n, u, T, ratio, dev=None, heat=None):
    """Collisions between groups: n (N, K), u (N, K, 2), T (N, K), dev (N, K, 3): xx, xy, yy of the velocity variance minus k T / m [(m/s)^2], heat (N, K, 2): mean of C C^2,
    C = velocity relative to the flow of the group [(m/s)^3] (both default 0).
    Returns loss (N, K) per molecule [1/s] and what is made per second and volume: number (N, K), momentum / m (N, K, 2), second moments (N, K, 4: xx, xy, yy, zz), v v^2 (N, K, 2).
    Sums over the groups keep number, momentum and energy.
    Exact Boltzmann gain for Maxwell molecules with isotropic scattering, from its Fourier form (Bobylev), up to third moments: with s = (1 + cosine of the scattering angle) / 2,
    evenly spread between 0 and 1, and D = u_i - u_j, the products of i and j have
      velocity     u_s = s u_i + (1 - s) u_j                              the faster product keeps more of the motion of the hot molecule
      temperature  T_s = s T_i + (1 - s) T_j
      variance     k T_s / m + s (3 s - 1) / 2 dev_i + (1 - s) (2 - 3 s) / 2 dev_j + s (1 - s) / 2 (|D|^2 - D D)          half of the anisotropy survives a collision
      heat         s^2 heat_i + (1 - s)^2 heat_j + 3 s (1 - s) (s dev_i - (1 - s) dev_j) D                               two thirds of the heat flux survive: Prandtl number 2/3"""
    N, C = n.shape
    dev = np.zeros((N, C, 3)) if dev is None else dev
    heat = np.zeros((N, C, 2)) if heat is None else heat
    loss, num, mom, sec, third = np.zeros((N, C)), np.zeros((N, C)), np.zeros((N, C, 2)), np.zeros((N, C, 4)), np.zeros((N, C, 2))
    low = T[0] * ratio ** (np.arange(1, N)[:, None] - 0.5)              # lower end of the range of every group above 0
    low, top = np.concatenate([np.zeros((1, C)), low]), np.concatenate([low, np.full((1, C), np.inf)])

    def add(where, rate, u, var, dev, heat):
        """rate molecules with mean velocity u, variance var (every direction) + dev, and heat"""
        uu = np.stack([u[..., 0]**2, u[..., 0] * u[..., 1], u[..., 1]**2, 0 * var], -1)
        c = np.concatenate([dev, -dev[..., :1] - dev[..., 2:]], -1) + var[..., None] * np.array([1.0, 0, 1, 1])
        num[where] += rate
        mom[where] += rate[..., None] * u
        sec[where] += rate[..., None] * (uu + c)
        third[where] += rate[..., None] * (u * ((u**2).sum(-1) + 3 * var)[..., None] + 2 * times(c, u) + heat)

    for j in range(1, N):
        r = self_rate(T[j]) * n[j]
        loss[j] += r
        add(j, r * n[j], u[j], K_B / M_D2 * T[j], 0 * dev[j], heat[j] / 3)          # among themselves: relaxation with the right viscosity and heat conduction
        for i in range(j):
            D = u[i] - u[j]
            slip = (D**2).sum(1)
            K = pair_rate(T[i] + T[j], slip)
            loss[i] += K * n[j]
            loss[j] += K * n[i]
            if min(n[i].max(), n[j].max()) < 1e-10 * n.max():
                continue                            # an empty group
            both, gap = 2 * K * n[i] * n[j], T[i] - T[j]
            gap = np.where(np.abs(gap) < 1e-6 * T[j], -1e-6 * T[j], gap)
            a, b = np.clip((low - T[j]) / gap, 0, 1), np.clip((top - T[j]) / gap, 0, 1)
            a, b = np.minimum(a, b), np.maximum(a, b)
            shear = (slip[:, None] * np.array([1.0, 0, 1]) - np.stack([D[:, 0]**2, D[:, 0] * D[:, 1], D[:, 1]**2], 1)) / 2
            for x in (-1 / 3**0.5, 1 / 3**0.5):                         # two Gauss points per range: exact up to s^3
                s = (a + b) / 2 + x * (b - a) / 2
                S = s[..., None]
                rest = s * (1 - s) * slip / 3                           # trace of the last term of the variance
                add(slice(None), both * (b - a) / 2, S * u[i] + (1 - S) * u[j], K_B / M_D2 * (s * T[i] + (1 - s) * T[j]) + rest,
                    S * (3 * S - 1) / 2 * dev[i] + (1 - S) * (2 - 3 * S) / 2 * dev[j] + S * (1 - S) * shear - rest[..., None] * np.array([1.0, 0, 1]),
                    S**2 * heat[i] + (1 - S)**2 * heat[j] + 3 * S * (1 - S) * times(S * dev[i] - (1 - S) * dev[j], D))
    return loss, num, mom, sec, third


def times(tensor, v):
    """In-plane part (xx, xy, yy, ...) of a symmetric tensor times a vector in the plane."""
    return np.stack([tensor[..., 0] * v[..., 0] + tensor[..., 1] * v[..., 1], tensor[..., 1] * v[..., 0] + tensor[..., 2] * v[..., 1]], -1)


class Anderson:
    """Anderson acceleration of a fixed-point iteration y = G(y) with the last `depth` rounds (Walker & Ni, SIAM J. Numer. Anal. 49 (2011) 1715).
    Only for an iteration that is near its end: far from it the extrapolation can leave the physical range (seen in dense gas with only hot inflow)."""

    def __init__(self, depth=5):
        self.depth, self.used, self.got = depth, [], []

    def __call__(self, used, got):
        self.used, self.got = [*self.used, used][-self.depth - 1:], [*self.got, got][-self.depth - 1:]
        if len(self.got) < 2:
            return got
        G, F = np.stack(self.got, 1), np.stack(self.got, 1) - np.stack(self.used, 1)
        return got - np.diff(G, axis=1) @ np.linalg.lstsq(np.diff(F, axis=1), F[:, -1], rcond=1e-8)[0]


def solve(geometry, mesh_size, gates, *, ratio=2.0, rate=rate_d2, prandtl=2 / 3, es=True, zeta_pump=0.3, absorbance=None, T_wall=300.0, T_reflect=None, released=None, start=None,
          D=48, S=None, S_hot=16, mesh=None, tol=1e-5, outer=60, **kw):
    """As dvm.solve (accelerate is on). "fractions" are of the whole inflow; "n", "u", "T" of all groups together; "groups": density per group (N, K) [1/m^3];
    "energy": [W/m] lost by the hot groups, given to group 0; "cold": the result of dvm.solve for group 0; "rounds": how often hot groups and group 0 were solved in turn.
    "gates": as dvm.solve, the speeds of all groups one after the other. "hot_up": gate -> what the hot groups bring through it, [1/(m s)] and [W/m].
    start: an earlier result on the same mesh. Its number of groups is kept as a minimum: an inflow that wavers around a limit between groups does not make the answer jump (0.1-0.2 %)."""
    if start is not None and mesh is None:
        mesh = start["mesh"]
    if mesh is None:
        panels, nodes, triangles, _ = build_mesh(geometry, mesh_size)
        mesh = dvm.Mesh(nodes, triangles, panels, D)
    P, w, C = mesh.panels, mesh.area, mesh.K
    gas = {g: [{**x, "V": np.asarray(x.get("V", (0, 0, 0)), float)} for x in ([v] if isinstance(v, dict) else v)] for g, v in gates.items()}
    absorb = complete_absorbance(P, absorbance, zeta_pump)
    T_panel = panel_temperatures(P, T_wall, gate_temperatures(P, gas, absorb, T_reflect))[1]
    T0 = np.nanmin(T_panel)
    total_T = [x["T"] + HEAT * (x["V"]**2).sum() for v in gas.values() for x in v]
    number = lambda T: int(max(round(np.log(T / T0) / np.log(ratio)), 0))
    N = 1 if not total_T or max(number(x["T"]) for v in gas.values() for x in v) == 0 else int(np.ceil(np.log(max(total_T) / T0) / np.log(ratio))) + 2
    N = max(N, len(start["groups"]) if start else 1)
    back = {g: t for g, t in gate_temperatures(P, gas, absorb, T_reflect).items() if np.isfinite(t)}
    kw = dict(kw, rate=rate, prandtl=prandtl, es=es, zeta_pump=zeta_pump, absorbance=absorbance, T_wall=T_wall, T_reflect=back, mesh=mesh, D=D, accelerate=True)
    own = np.zeros(mesh.B) if released is None else np.asarray(released(P) if callable(released) else released, float)
    if N == 1:
        s = dvm.solve(geometry, mesh_size, gas, released=released, S=S, tol=tol, start=start and start["cold"], **kw)
        return {**s, "groups": s["n"][None], "energy": (0.0, 0.0), "cold": s, "rounds": 1}

    part = [{g: [x for x in v if min(number(x["T"]), N - 1) == k] for g, v in gas.items()} for k in range(N)]
    v0, zeta = np.sqrt(2 * K_B * T0 / M_D2), panel_zeta(P, zeta_pump, absorb)
    n0 = max(sum(x["n"] for x in v) for v in gas.values())
    c1, w1 = speed_quadrature(S_hot)
    grid, came = [None], [None]
    out_of = np.stack([P["p1"][:, 1] - P["p0"][:, 1], P["p0"][:, 0] - P["p1"][:, 0]], 1) @ np.stack([mesh.ex, mesh.ey])
    crossing = mesh.w * np.clip(-out_of, 0, None)
    entering, energy_in = 0.0, 0.0
    for k in range(1, N):
        top = max([2 * ratio ** (k + 0.5)] + [(x["T"] + HEAT * (x["V"]**2).sum()) / T0 for v in part[k].values() for x in v])
        grid.append((c1 * np.sqrt(top), w1 * top, 1 / top))
        came.append(dvm.incoming(mesh, part[k], grid[k][0], grid[k][2], n0, T0)[1])
        c, q, _ = grid[k]
        entering += np.einsum("bd,bds,s->", crossing, came[k][..., 0], q * c)
        energy_in += np.einsum("bd,bdsk,sk->", crossing, came[k], np.stack([q * c**3, q * c], 1))
    nothing = np.zeros(mesh.B)
    deviator = lambda second, u, variance: second - np.stack([u[:, 0]**2 + variance, u[:, 0] * u[:, 1], u[:, 1]**2 + variance], 1)

    def gaussian(num, mom, sec, third):
        """number, velocity, temperature [K], temperature tensor xx, xy, yy [K], mean of C C^2 [(m/s)^3]"""
        d = np.maximum(num, 1e-300)
        x = mom / d[:, None]
        t = np.maximum(HEAT * (sec[:, [0, 2, 3]].sum(1) / d - (x**2).sum(1)), 0.01 * T0)
        cov = deviator(sec[:, :3] / d[:, None], x, 0)
        return num, x, t, M_D2 / K_B * cov, third / d[:, None] - x * ((x**2).sum(1) + t / HEAT)[:, None] - 2 * times(cov, x)


    def sweep(k, num, mom, sec, third, loss, gout=None):
        """Group k with what exchange says is made: averages n, u, T, dev, flux of heat per triangle, arriving particles and energy per panel."""
        c, q, ref = grid[k]
        d, x, t, L, Q = gaussian(num, mom, sec, third)
        d, x, t = d / loss / n0, x / v0, t / T0
        src, stress, out = np.zeros((C, 3, 6)), np.empty((C, 3, 3)), np.empty((C, 3, 3))
        src[..., 0], src[..., 1:3], src[..., 3] = d[:, None], (d[:, None] * x)[:, None], (d * (t - 1 + 2 / 3 * (x**2).sum(1)))[:, None]
        src[..., 4:] = (d[:, None] * Q / v0**3)[:, None]
        stress[:] = (d[:, None] * (L / (2 * T0) + np.stack([x[:, 0]**2, x[:, 0] * x[:, 1], x[:, 1]**2], 1)))[:, None]
        # Prandtl number "infinite": the source is the Gaussian with exactly this tensor
        m, hits, heat = mesh.sweep(src, nothing, np.zeros((mesh.B, len(c), 2)), np.ascontiguousarray(loss / v0), c, q, True, came[k], gout, 1e12, ref, stress=stress, stressout=out)
        m = m.mean(1)
        n = np.maximum(m[:, 0], 1e-14)
        x = m[:, 1:3] / n[:, None]
        t = 1 + m[:, 3] / n - 2 / 3 * (x**2).sum(1)
        good = (m[:, 0] > 1e-13) & (t > 1e-3)
        n, x, t = np.where(good, n, 1e-14), np.where(good[:, None], x, 0), np.where(good, t, ratio**k)
        # Where a beam dies out within a cell, the linear profile undershoots behind it. Cut to zero there, the group would collide more often than the flight gave:
        # keep the total (rebalance, as in neutron transport). Without such cells the factor is 1.
        true, cut = (loss * w) @ m[:, 0], (loss * w) @ n
        n = np.maximum(n * (true / cut if true > 0 else 1), 1e-14)
        cov = deviator(out.mean(1) / n[:, None], x, 0)
        Q = m[:, 4:] / n[:, None] - x * ((x**2).sum(1) + 1.5 * t)[:, None] - 2 * times(cov, x)
        return n * n0, x * v0, t * T0, np.where(good[:, None], cov - (t / 2)[:, None] * np.array([1.0, 0, 1]), 0) * v0**2, np.where(good[:, None], Q, 0) * v0**3, hits, heat

    n, u, T = np.full((N, C), 1e-14 * n0), np.zeros((N, C, 2)), np.tile(T0 * ratio ** np.arange(N)[:, None], (1, C)).astype(float)
    hits, heat = np.zeros((N, mesh.B)), np.zeros((N, mesh.B))
    s, old, partner, size, passes = start and start["cold"], None, {}, 0.0, 0
    mix, used, change, history = Anderson(), None, 1.0, []
    dev, flux = np.zeros((N, C, 3)), np.zeros((N, C, 2))
    loss, num, mom, sec, third = exchange(n, u, T, ratio, dev, flux)
    for k in range(1, N):                           # start: the hot gas alone, so that group 0 has what the walls send back, also when all the inflow is hot
        if came[k].any():
            n[k], u[k], T[k], dev[k], flux[k], hits[k], heat[k] = sweep(k, num[k], mom[k], sec[k], third[k], loss[k])
    for rounds in range(1, outer + 1):
        s = dvm.solve(geometry, mesh_size, part[0], released=own + (1 - zeta) * hits.sum(0) * n0 * v0 / P["length"], start=s, tol=min(1e-3, max(0.1 * tol, 0.03 * change)),
                      S=S or 16, T_max=size or None, **partner, **kw)
        dev[0] = deviator(s["stress"] / s["n"][:, None], s["u"], K_B / M_D2 * s["T"])
        flux[0] = 2 / M_D2 * s["q"] / s["n"][:, None]
        got = np.concatenate([s["n"] / n0, s["u"].ravel() / v0, s["T"] / T0])
        # group 0 as the hot groups see it: predicted from the last rounds
        y = mix(used, got) if mix.got or (history and history[-1] < 0.01) else got      # plain repetition is slow but safe, so first that
        n[0], u[0], T[0] = np.maximum(y[:C], 0.2 * got[:C]) * n0, y[C:3 * C].reshape(C, 2) * v0, np.maximum(y[3 * C:], 0.2 * got[3 * C:]) * T0
        used = np.concatenate([n[0] / n0, u[0].ravel() / v0, T[0] / T0])
        if rounds < 4:                              # speed points of group 0: follow its temperature at first, then keep them
            size = max(size, 1.5 * s["T"].max(), np.nanmax(T_panel))
        # what comes in from outside: without the molecules of hot groups that a wall sends back into group 0
        inflow = s["inflow"] + (entering - ((1 - zeta) * hits.sum(0)).sum()) * n0 * v0
        frac = {o: (f * s["inflow"] + (zeta * hits.sum(0))[P["label"] == ("pump" if o == "pumped" else o)].sum() * n0 * v0) / inflow for o, f in s["fractions"].items()}
        new = np.array([*frac.values()])
        change = 1.0 if old is None else np.abs(new - old).max()
        history.append(change)
        if rounds > 3 and max(history[-2:]) < tol:
            n[0], u[0], T[0] = s["n"], s["u"], s["T"]
            break
        if rounds > 20 and min(history[-11:]) >= min(history[:-11]) and min(history) < 100 * tol:
            # it has stopped falling: where a beam dies out within one cell, a nearly empty group flickers there
            warnings.warn(f"hot groups: the fractions still change by {max(history[-11:]):.0e} per round; a finer mesh at the gates helps")
            break
        old = new
        first, best, stuck = None, np.inf, 0
        for _ in range(300):                        # hot groups in the given group 0, no more exactly than group 0 itself is known in this round
            passes += 1
            loss, num, mom, sec, third = exchange(n, u, T, ratio, dev, flux)
            before = n[1:].copy()
            for k in range(1, N):
                if num[k] @ w < 1e-9 * (num.sum(0) @ w) and not came[k].any():
                    continue                        # nobody gets that hot
                n[k], u[k], T[k], dev[k], flux[k], hits[k], heat[k] = sweep(k, num[k], mom[k], sec[k], third[k], loss[k])
            change = np.abs(n[1:] - before).sum(0) @ w / (n[1:].sum(0) @ w)
            first = first or change
            best, stuck = min(best, change), 0 if change < best else stuck + 1
            if change < max(0.03 * tol, 0.1 * first) or stuck > 10:         # it can stop falling at about 1e-6: a few cells flip between two values
                break
        loss, num, mom, sec, third = exchange(n, u, T, ratio, dev, flux)
        _, U, t, L, Q = gaussian(num[0], mom[0], sec[0], third[0])
        partner = dict(partner=(loss[0], U, t, num[0], np.concatenate([L, Q], 1)))
    else:
        raise RuntimeError(f"hot groups and cold gas do not settle in {outer} rounds")
    ret = {g: dict(r) for g, r in s["gates"].items()}           # what leaves through the gates: group 0, then the hot groups with their own speeds
    loss, num, mom, sec, third = exchange(n, u, T, ratio, dev, flux)
    for k in range(1, N):
        if num[k] @ w < 1e-9 * (num.sum(0) @ w) and not came[k].any():
            continue
        c, q, _ = grid[k]
        gout = np.zeros((mesh.B, mesh.ND, len(c), 2))
        sweep(k, num[k], mom[k], sec[k], third[k], loss[k], gout)
        for r in ret.values():
            p = r["panels"]
            f, h = gout[p][..., 0], gout[p][..., 1]
            r["speed"] = np.concatenate([r["speed"], c * v0])
            r["flux"] = np.concatenate([r["flux"], mesh.w * np.clip(out_of[p], 0, None)[:, :, None] * f * (q * c) * zeta[p][:, None, None] * n0 * v0], 2)
            r["energy"] = np.concatenate([r["energy"], 0.5 * M_D2 * v0**2 * (c**2 + np.divide(h, f, out=np.zeros_like(f), where=f != 0))], 2)
    unit = 0.5 * M_D2 * v0**3 * n0
    hot_up = {g: ((zeta * hits.sum(0))[r["panels"]].sum() * n0 * v0, (zeta * heat.sum(0))[r["panels"]].sum() * unit) for g, r in ret.items()}
    lost = unit * (energy_in - heat[1:].sum())
    given = 0.5 * M_D2 * w @ (sec[0][:, [0, 2, 3]].sum(1) - loss[0] * n[0] * (3 * K_B * T[0] / M_D2 + (u[0]**2).sum(1)))
    all_n = n.sum(0)
    all_u = (n[..., None] * u).sum(0) / all_n[:, None]
    all_T = (n * (T + HEAT * ((u - all_u)**2).sum(2))).sum(0) / all_n
    return {"fractions": frac, "gates": ret, "hot_up": hot_up, "inflow": inflow, "balance": sum(frac.values()), "entering": entering * n0 * v0, "hits": hits.sum() * n0 * v0, "n": all_n, "u": all_u, "T": all_T,
            "groups": n, "energy": (lost, given), "cold": s, "mesh": mesh, "rounds": rounds, "passes": passes, "history": history}
