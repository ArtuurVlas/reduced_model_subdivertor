"""Hot molecules in cold gas, as groups of the same gas a factor RATIO apart in temperature, with collisions between every pair of groups.

A real collision shares the energy of two molecules; the rest of the gas notices nothing. BGK relaxes everything to one Maxwellian. Here group 0 is the gas around the
temperature of the walls, group k the gas around RATIO^k times the local temperature of group 0. Every group has its own density, flow, temperature and distribution.
  Pair of groups i, j: K n_i n_j collisions, K = mean of g Q(g) over their relative speeds g, Q the cross section (collisions/gas.py). Where the products go, how fast and in which
  direction is the Boltzmann equation for Maxwell molecules with isotropic scattering: see exchange. Every product goes to the group in whose range its temperature is;
  the products that reach a group form one Gaussian with their own mean velocity, velocity variance (a tensor) and heat flux.
  Inside group 0: BGK, Shakhov or ES-BGK with the measured viscosity. Inside the others: BGK.
  Whatever a wall sends back is in group 0. Without hot gas this is exactly dvm.solve.
  Gas that comes in as Maxwellians: each goes to the group of its temperature, fast and slow molecules alike. Gas that comes in molecule by molecule: see divide.
Published parts: multigroup slowing down of fast particles (Stamnes et al. 1991), pairwise collision terms (Bobylev et al. 2018); the combination is ours (user agreed 2026-12-25).
RATIO is a resolution, not a physical number. As it goes to 1 the model converges to particle simulation of real pair collisions only for a uniform gas with one collision rate for all
speeds (Maxwell molecules) that starts from Maxwellians at rest (docs/research/reference_checks/hot_molecules/groups_uniform.py). A room with walls and gates, or real D2, whose
collision rate depends on speed, goes to a limit near the Boltzmann equation, not to it: docs/research/2026-12-25-why-not-exact.md.
"""
import warnings

import numpy as np

from collisions import dvm
from collisions.gas import pair_rate, rate_d2, self_rate
from radiosity.constants import K_B, M_D2
from radiosity.gatesource import complete_absorbance, gate_temperatures
from radiosity.mesh import build_mesh
from radiosity.solver import panel_zeta
from radiosity.walls import panel_temperatures

HEAT = M_D2 / (3 * K_B)         # K per (m/s)^2
# Largest gap in the balance of a group, and largest part of its collisions that may be cut to zero. Measured: right results up to 5e-4 and 5e-4 (tol 1e-3: 1e-3), wrong ones from 4e-2
# and 0.8 (docs/research/2026-12-26-constructed-solutions.md).
class NotSettled(RuntimeError):
    """The rounds between hot groups and cold gas go on changing."""


GAP, CUT = 1e-2, 2e-2


def limits_of(ratio, N):
    """Lower ends of groups 1 ... N - 1, in units of the temperature of group 0, a factor ratio apart."""
    return ratio ** (np.arange(1, N) - 0.5)


def width(limits):
    """Upper over lower end of every group; the first and the last, open at one side, as their neighbour."""
    if len(limits) < 2:
        return np.repeat(limits**2, len(limits) + 1)
    q = limits[1:] / limits[:-1]
    return np.concatenate([q[:1], q, q[-1:]])


def exchange(n, u, T, ratio, dev=None, heat=None):
    """Collisions between groups: n (N, K), u (N, K, 2), T (N, K), dev (N, K, 3): xx, xy, yy of the velocity variance minus k T / m [(m/s)^2], heat (N, K, 2): mean of C C^2,
    C = velocity relative to the flow of the group [(m/s)^3] (both default 0).
    ratio: factor between the groups, or the lower ends of groups 1, 2, ... in units of T[0].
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
    limits = limits_of(ratio, N) if np.ndim(ratio) == 0 else ratio
    low = T[0] * limits[:, None]
    low, top = np.concatenate([np.full((1, C), -np.inf), low]), np.concatenate([low, np.full((1, C), np.inf)])

    widths = width(limits)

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
            # Which group: by temperature, evenly spread from T_j to T_i, but over at least the width of one group. When T_i and T_j are nearly the same, all products
            # would otherwise jump together from one group to the next, and narrow groups in warm gas flicker for ever. Vanishes as ratio goes to 1.
            middle = (T[i] + T[j]) / 2
            q = widths[np.searchsorted(limits, middle / T[0])]
            wide = np.where(gap > 0, 1, -1) * np.maximum(np.abs(gap), (q**0.5 - q**-0.5) * middle)
            a, b = np.clip((low - middle) / wide + 0.5, 0, 1), np.clip((top - middle) / wide + 0.5, 0, 1)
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


def hottest(a, mass=M_D2):
    """Temperature [K] that the gas of the molecules a (argument arriving of dvm.solve) has at least somewhere: that of its mean energy, or the lowest at which gas at rest gives a molecule
    as energetic as the fastest one here with a chance of one in a thousand. Colder than the hottest gas, never hotter but for that chance: for gas at the walls' temperature it finds no hot gas."""
    E, w = energies(a, mass)
    x = 10.0
    for _ in range(50):                         # chance that one of N molecules has more than x k T: N (1 + x) exp(-x)
        x = np.log(len(E) * 1e3 * (1 + x))
    return max(w @ E / w.sum() / 2, E[w > 0].max() / x)


def energies(a, mass=M_D2):
    """energy / k [K] and strength of molecules"""
    return mass / (2 * K_B) * (np.asarray(a["velocity"], float)**2).sum(1), np.asarray(a["strength"], float)


def divide(E, w, limits, T0):
    """To which group belong molecules that come in one by one, with energies E [K] and strengths w? limits: as in solve, in units of T0 [K].
    Returns the part of every molecule in every group (molecules, N), adding up to 1, the part of the inflow (N) and the temperature (N) [K] of the gas in every group.
    A single molecule has an energy, no temperature: a molecule of 1000 K is hot gas, or the tail of cold gas. A group is gas close to one Maxwellian; that is what exchange assumes, and what a
    Maxwellian inflow is here. So the inflow is seen as a sum of Maxwellians at rest, one per group, each at a temperature in the range of its group: the sum that is most likely to give
    these molecules (maximum likelihood, found by expectation maximisation: Dempster, Laird & Rubin 1977). It only decides who goes where: a molecule belongs to every group with the chance that it comes from the
    Maxwellian of that group. Place, velocity and strength stay as measured, so flux, momentum and energy are kept exactly, and molecules drawn from one Maxwellian per group go
    back to their groups. The angle does not matter: at rest all Maxwellians have the same angles.
    Splitting by the energy itself would put a third of the molecules of cold gas in hot groups (docs/research/2026-12-27-real-inflow.md)."""
    N = len(limits) + 1
    low, top = T0 * np.append(0.0, limits), T0 * np.append(limits, np.inf)
    E = np.maximum(E, 1e-6 * E.max())
    # chance per energy that gas at T crosses the gate with E: E / T^2 exp(-E / T)
    log = lambda E, share, T: np.log(np.maximum(share, 1e-300)) - 2 * np.log(T) - E[:, None] / T

    def chances(E, share, T):
        x = log(E, share, T)
        x = np.exp(x - x.max(1, keepdims=True))
        return x / x.sum(1, keepdims=True)

    i = np.unique(np.floor(100 * np.log(E)), return_inverse=True)[1].ravel()          # the search on energies 1 % apart: the same result, much faster
    W = np.bincount(i, w)
    e, W = np.bincount(i, w * E)[W > 0] / W[W > 0], W[W > 0] / w.sum()
    share, T = np.full(N, 1 / N), T0 * np.append(1.0, limits * width(limits)[1:]**0.5)
    for _ in range(5000):
        r = W[:, None] * chances(e, share, T)
        new = r.sum(0)
        T = np.where(new > 1e-12, np.clip(e @ r / np.maximum(2 * new, 1e-300), low, top), T)
        change, share = np.abs(new - share).max(), new
        if change < 1e-6:
            break
    return chances(E, share, T), share, T


def solve(geometry, mesh_size, gates, *, ratio=2.0, limits=None, rate=rate_d2, prandtl=2 / 3, es=True, zeta_pump=0.3, absorbance=None, T_wall=300.0, T_reflect=None, released=None, start=None, arriving=None,
          D=24, S=None, S_hot=None, mesh=None, tol=1e-4, outer=60, imposed=None, guest=None, **kw):
    """As dvm.solve (accelerate is on). "fractions" are of the whole inflow; "n", "u", "T" of all groups together; "groups": density per group (N, K) [1/m^3];
    "energy": [W/m] lost by the hot groups, given to group 0; "cold": the result of dvm.solve for group 0; "rounds": how often hot groups and group 0 were solved in turn.
    "gates": as dvm.solve, the speeds of all groups one after the other. "hot_up": gate -> what the hot groups bring through it, [1/(m s)] and [W/m].
    "group_balance": per group what is missing (+) or too much (-) of its molecules, relative to all that come in and are made; a warning if it is more than GAP. "cut_off": per group the part
    of its collisions in cells where its density came out negative and was set to zero; a warning if it is more than CUT.
    limits: instead of ratio, the lower ends of groups 1, 2, ... in units of the temperature of group 0 (refined: narrow groups where they matter).
    start: an earlier result on the same mesh, also with other groups. With the same ratio its number of groups is kept as a minimum: an inflow that wavers around a limit
    between groups does not make the answer jump (0.1-0.2 %).
    imposed: for tests with a chosen solution: function of the group number that returns the argument imposed of dvm.solve for that group. Then it stops when density and temperature of
    the whole gas change by less than tol in every cell and every group closes; steady without closing is an error.
    S, S_hot: speeds of group 0 and of the others; default: as many as the temperatures ask for (dvm.speeds_needed).
    arriving: as dvm.solve, gates whose gas comes in molecule by molecule; divided over the groups by divide. The Maxwellians of such a gate in gates then only help to choose the number of groups
    (with the molecules themselves: hottest) and give the temperature of what a partly absorbing gate sends back. "shares": gate -> part of its inflow per group.
    guest: another gas that collides with this one and makes D2 at the walls (atomgroups.AtomGroups), swept together with the hot groups. The result is then only the part of the D2.
    None if no group but the first is needed: then there is a better solver for it (atoms.solve without ratio)."""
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
    total_T = [x["T"] + HEAT * (x["V"]**2).sum() for v in gas.values() for x in v] + [hottest(a) for a in (arriving or {}).values()] + (guest.temperatures() if guest else [])
    # number of a temperature, of all groups, and lower ends; the same groups as the start: at least as many
    N = 1 if not total_T or max(total_T) < T0 * (ratio**0.5 if limits is None else limits[0]) else int(np.ceil(np.log(max(total_T) / T0) / np.log(ratio))) + 2 if limits is None else len(limits) + 1
    before = start.get("limits") if start is not None else None
    same = before is not None and len(before) and np.allclose(before[0], ratio**0.5 if limits is None else limits[0]) and (np.allclose(width(before), ratio) if limits is None else len(before) == len(limits) and np.allclose(before, limits))
    N = max(N, len(before) + 1 if same else 1)
    if limits is None:
        limits = limits_of(ratio, N)
    else:
        ratio, limits = None, np.asarray(limits, float)[:N - 1]
    number = lambda T: int(np.searchsorted(limits, T / T0, side="right"))
    back = {g: t for g, t in gate_temperatures(P, gas, absorb, T_reflect).items() if np.isfinite(t)}
    kw = dict(kw, rate=rate, prandtl=prandtl, es=es, zeta_pump=zeta_pump, absorbance=absorbance, T_wall=T_wall, T_reflect=back, mesh=mesh, D=D, accelerate=True)
    own = np.zeros(mesh.B) if released is None else np.asarray(released(P) if callable(released) else released, float)
    dvm.refuse_empty(mesh, gas if guest is None else {g: gas.get(g, []) + guest.gates.get(g, []) for g in {**gas, **guest.gates}}, own)
    if guest and N == 1:
        return None
    speed = {g: np.hypot(*np.asarray(a["velocity"], float)[:, :2].T) for g, a in (arriving or {}).items()}           # in the plane
    reach = min(dvm.speed_quadrature(S or 8)[0][-1], 5.5)                   # the speeds of dvm.solve go at least up to reach sqrt(2 k T_max / m)
    if N == 1:
        if arriving:
            need = max(M_D2 / (2 * K_B) * (v.max() / reach)**2 for v in speed.values())
            kw.update(arriving=arriving, **({"T_max": need} if need > max(np.nanmax(T_panel), *(x["T"] for v in gas.values() for x in v)) else {}))
        s = dvm.solve(geometry, mesh_size, gas, released=released, S=S, tol=tol, start=start and start["cold"], **kw)
        gap = (s["inflow"] + s["imposed"] - s["leaving"]) / (s["inflow"] + abs(s["imposed"]))
        return {**s, "groups": s["n"][None], "energy": (0.0, 0.0), "cold": s, "rounds": 1, "ratio": ratio, "limits": limits, "group_balance": np.array([gap]), "cut_off": np.zeros(1), "through": np.array([s["inflow"]]),
                "shares": {g: np.ones(1) for g in arriving or {}}}

    part = [{g: [x for x in v if min(number(x["T"] + HEAT * (x["V"]**2).sum()), N - 1) == k] for g, v in gas.items()} for k in range(N)]
    chance, shares = {}, {}                     # gates molecule by molecule: part of every molecule in every group
    for g, a in (arriving or {}).items():
        E, strength = energies(a)
        chance[g], shares[g], t = divide(E, strength, limits, T0)
        density = shares[g] * strength.sum() / P["length"][P["label"] == g].sum() / np.sqrt(K_B * t / (2 * np.pi * M_D2))
        for k in range(N):
            part[k][g] = [{"n": density[k], "T": t[k], "V": np.zeros(3)}]                 # for the speeds and the start only
        gas[g] = [part[k][g][0] for k in range(N)]
    warmest = max(np.nanmax(T_panel), limits[0] * T0)

    def members(k, fastest):
        """The molecules of group k, as arriving; the few too fast for its speeds go to the next group."""
        out = {}
        for g, a in (arriving or {}).items():
            if k < N - 1:
                far = speed[g] > fastest
                chance[g][far, k + 1] += chance[g][far, k]
                chance[g][far, k] = 0
            w = np.asarray(a["strength"], float) * chance[g][:, k]
            some = w > 0
            some[speed[g].argmin()] = True          # none in this group: one without strength
            out[g] = {"place": np.asarray(a["place"], float)[some], "velocity": np.asarray(a["velocity"], float)[some], "strength": w[some]}
        return out

    v0, zeta = np.sqrt(2 * K_B * T0 / M_D2), panel_zeta(P, zeta_pump, absorb)
    first = members(0, reach * np.sqrt(2 * K_B * warmest / M_D2)) if arriving else None
    n0 = max(sum(x["n"] for x in v) for v in gas.values())
    if guest:
        guest.begin(T0, limits)
        n0 = max(n0, 1e-3 * guest.n0)               # also if no D2 comes in
    grid, came = [None], [None]
    given = np.zeros((N, 2))                    # what comes in through the edge, and from an imposed source [n0 v0 m]
    cut_off = np.zeros(N)                       # part of the collisions of a group in cells where its density came out negative and was set to zero
    middle = np.concatenate([[1.0], limits * width(limits)[1:]**0.5])            # of every group
    out_of = np.stack([P["p1"][:, 1] - P["p0"][:, 1], P["p0"][:, 0] - P["p1"][:, 0]], 1) @ np.stack([mesh.ex, mesh.ey])
    crossing = mesh.w * np.clip(-out_of, 0, None)
    entering, energy_in = 0.0, 0.0
    extra = [{}]
    for k in range(1, N):
        top = max([2 * limits[k - 1] * width(limits)[k]] + [(x["T"] + HEAT * (x["V"]**2).sum()) / T0 for v in part[k].values() for x in v])
        low = limits[k - 1]                         # in units of the lowest temperature of the group: spread, and the drifts in it
        beams = tuple((round(x["T"] / T0 / low, 2), round(float(np.sqrt((x["V"]**2).sum() / low) / v0), 2)) for v in part[k].values() for x in v if (x["V"]**2).any())
        beams += guest.knocked(k, low, v0) if guest else ()
        while True:
            c, q, ref = dvm.speeds(S_hot or dvm.speeds_needed(1.0, round(top / low, 2), beams), round(top / low, 2))
            if k < N - 1 or not arriving or c[-1] * np.sqrt(low) * v0 >= max(v.max() for v in speed.values()):
                break
            top *= 1.2                              # the last group has to take the fastest molecule
        grid.append((c * np.sqrt(low), q * low, ref / low))
        came.append(dvm.incoming(mesh, part[k], *grid[k][::2], n0, T0, members(k, c[-1] * np.sqrt(low) * v0), grid[k][1])[1])
        c, q, _ = grid[k]
        extra.append({})
        if imposed is not None:
            load, ends, alone = imposed(k)(mesh, *grid[k][::2], n0, T0, rate)
            extra[k], zeta = dict(load=load, ends=ends), np.where(alone, 1.0, zeta)
        entering += np.einsum("bd,bds,s->", crossing, came[k][..., 0], q * c)
        given[k, 0] = np.einsum("bd,bds,s->", crossing, came[k][..., 0], q * c)
        if extra[k]:
            given[k] += (0 if ends is None else np.einsum("bd,bdes,s->", crossing, ends[:, :, :, 0], q * c) / 2, 0 if load is None else mesh.w * np.einsum("dkis,s->", load[:, :, :, 0], q * c))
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
        m, hits, heat = mesh.sweep(src, nothing, np.zeros((mesh.B, len(c), 2)), np.ascontiguousarray(loss / v0), c, q, True, came[k], gout, 1e12, ref, stress=stress, stressout=out, **extra[k])
        m = m.mean(1)
        n = np.maximum(m[:, 0], 1e-14)
        x = m[:, 1:3] / n[:, None]
        t = 1 + m[:, 3] / n - 2 / 3 * (x**2).sum(1)
        good = (m[:, 0] > 1e-13) & (t > 1e-3)
        n, x, t = np.where(good, n, 1e-14), np.where(good[:, None], x, 0), np.where(good, t, middle[k])
        # Where a beam dies out within a cell, the linear profile undershoots behind it. Cut to zero there, the group would collide more often than the flight gave:
        # keep the total (rebalance, as in neutron transport). Without such cells the factor is 1.
        true, cut = (loss * w) @ m[:, 0], (loss * w) @ n
        cut_off[k] = (loss * w) @ np.maximum(-m[:, 0], 0) / cut
        n = np.maximum(n * (true / cut if true > 0 else 1), 1e-14)
        cov = deviator(out.mean(1) / n[:, None], x, 0)
        Q = m[:, 4:] / n[:, None] - x * ((x**2).sum(1) + 1.5 * t)[:, None] - 2 * times(cov, x)
        return n * n0, x * v0, t * T0, np.where(good[:, None], cov - (t / 2)[:, None] * np.array([1.0, 0, 1]), 0) * v0**2, np.where(good[:, None], Q, 0) * v0**3, hits, heat

    n, u, T = np.full((N, C), 1e-14 * n0), np.zeros((N, C, 2)), np.tile(T0 * middle[:, None], (1, C))

    def collide():
        """What all collisions take out and make, as exchange"""
        made = exchange(n, u, T, limits, dev, flux) if guest is None or guest.molecules else tuple(np.zeros((N, C, *x)) for x in ((), (), (2,), (4,), (2,)))
        if guest is None:
            return made
        loss, num, *more = (a + b for a, b in zip(made, guest.collide(n, u, T, dev, flux)))
        loss = np.maximum(loss, 1e-6)               # [1/s]: without D2-D2 collisions, and no D yet, sweep would divide by nothing
        return loss, np.maximum(num, 1e-14 * n0 * loss), *more

    hits, heat = np.zeros((N, mesh.B)), np.zeros((N, mesh.B))
    s, old, partner, size, passes = start and start["cold"], None, [{}], warmest if arriving else 0.0, 0
    history = []
    dev, flux = np.zeros((N, C, 3)), np.zeros((N, C, 2))

    def hot_groups():
        """The hot groups in the given group 0, no more exactly than group 0 itself is known in this round; then what they do to group 0."""
        nonlocal passes, partner
        first, best, stuck = None, np.inf, 0
        for _ in range(300):
            passes += 1
            loss, num, mom, sec, third = collide()
            before = n[1:].copy()
            for k in range(1, N):
                if not filled(k, num, sec):
                    continue
                n[k], u[k], T[k], dev[k], flux[k], hits[k], heat[k] = sweep(k, num[k], mom[k], sec[k], third[k], loss[k])
            change = np.abs(n[1:] - before).sum(0) @ w / (n[1:].sum(0) @ w)
            if guest:
                change = max(change if n[1:].sum(0) @ w > 1e-6 * (n.sum(0) @ w) else 0.0, guest.sweep() @ w / (guest.n.sum(0) @ w))
            first = first or change
            best, stuck = min(best, change), 0 if change < best else stuck + 1
            if guest and passes % guest.passes == 0:      # always as many, so that a round is one and the same map: Anderson mixing (guest.mix) does the rest
                break
            if not guest and change < max(0.03 * tol, 0.1 * first) or stuck > 10:         # it can stop falling at about 1e-6: a few cells flip between two values
                break
        if guest:
            guest.mix((n, u, T, dev, flux), hits)
        loss, num, mom, sec, third = collide()
        _, U, t, L, Q = gaussian(num[0], mom[0], sec[0], third[0])
        # Of the molecules that the hot ones hit, most stay in group 0: that part follows the density of group 0 while it is solved. Left to the next round, the number
        # of molecules in group 0 would take tens of rounds to settle in dense gas (source iteration with much scattering, in neutron transport).
        hit = loss[0] * n[0]
        partner = [dict(partner=(loss[0], U, t, np.maximum(num[0] - hit, 0), np.concatenate([L, Q], 1), np.minimum(num[0] / np.maximum(hit, 1e-300), 1))),
                   dict(partner=(loss[0], U, t, num[0], np.concatenate([L, Q], 1)))]

    def balance():
        """Per group, for the state (n, u, T, dev, flux): (what comes in + imposed source + made by collisions - lost by collisions - what leaves) / (in + |source| + made), and the
        divisor [1/(m s)]. 0 if the state is a solution, nan for a group with hardly any gas. The densities are those of the state, not of the flight, so a group that was cut to zero shows here."""
        loss, num, *_ = collide()
        lost, made = (loss * n) @ w, num @ w
        came_in, source, out = given[:, 0] * n0 * v0, given[:, 1] * n0 * v0, hits.sum(1) * n0 * v0
        came_in[0], source[0], out[0] = s["inflow"], s["imposed"], s["leaving"]
        through = came_in + np.abs(source) + made
        some = through > (0.01 if guest is None else 0.1) * tol * through.sum()
        return np.where(some, (came_in + source + made - lost - out) / np.maximum(through, 1e-300), np.nan), through

    def wrong():
        """Groups that do not close, as text; empty if all is well."""
        gap, _ = balance()
        return "; ".join(f"group {k} of {N}: {abs(gap[k]):.1%} of its molecules missing or too many, {cut_off[k]:.1%} of its collisions where its density came out negative"
                         for k in range(N) if abs(gap[k]) > GAP)

    def filled(k, num, sec):
        """Is anybody that hot? Not if the collisions bring less than a hundredth of tol there, of the molecules and of their energy."""
        e = sec[..., [0, 2, 3]].sum(2) @ w
        return bool(extra[k]) or came[k].any() or num[k] @ w > 0.01 * tol * (num.sum(0) @ w) or e[k] > 0.01 * tol * e.sum()

    if same and "state" in start and len(start["groups"]) == N:             # go on where it stopped
        n, u, T, dev, flux = (x.copy() for x in start["state"])
        size = max(size, start["size"])
        hot_groups()
    elif start is not None and "state" in start:    # other groups: every old one to the new one in whose range it is, place by place
        a = start["state"]
        to = np.searchsorted(limits, a[2] / a[2][0], side="right")
        there = lambda k, x: (np.where(to == k, a[0], 0).reshape(a[0].shape + (1,) * (x.ndim - 2)) * x).sum(0)
        for k in range(N):
            d, own_u = there(k, np.ones_like(a[0])), there(k, a[1])
            good = d > 1e-10 * n0
            e = there(k, a[2] + HEAT * (a[1]**2).sum(2))
            n[k][good], u[k][good] = d[good], own_u[good] / d[good][:, None]
            T[k][good] = e[good] / d[good] - HEAT * (u[k][good]**2).sum(1)
        size = max(size, start["size"])
        hot_groups()
    else:
        loss, num, mom, sec, third = collide()
        if guest:
            for _ in range(10):                     # the D alone too, with what they make at the walls
                if guest.sweep() @ w < 0.05 * (guest.n.sum(0) @ w):
                    break
        for k in range(1, N):                       # start: the hot gas alone, so that group 0 has what the walls send back, also when all the inflow is hot
            if came[k].any():
                n[k], u[k], T[k], dev[k], flux[k], hits[k], heat[k] = sweep(k, num[k], mom[k], sec[k], third[k], loss[k])
    def whole():
        """density, flow and temperature of all groups together"""
        total = n.sum(0)
        flow = (n[..., None] * u).sum(0) / total[:, None]
        return total, flow, (n * (T + HEAT * ((u - flow)**2).sum(2))).sum(0) / total

    easy = false = 0
    for rounds in range(1, outer + 1):
        at_walls = own + (1 - zeta) * hits.sum(0) * n0 * v0 / P["length"] + (0 if guest is None else guest.stuck() / 2 / P["length"])
        for form, begin in ((partner[0], s), (partner[-1], s), (partner[-1], None))[rounds < easy:]:
            try:
                s = dvm.solve(geometry, mesh_size, part[0], released=at_walls, start=begin,
                              tol=min(1e-3, max(0.1 * tol, 0.03 * (history[-1] if history else 1.0))) if guest is None else min(1e-3, max(0.03 * tol, 0.003 * (history[-1] if history else 1.0))), S=S, T_max=size or None, arriving=first, **form, **kw, **({} if imposed is None else dict(imposed=imposed(0))))
                break
            except RuntimeError as e:               # far from the answer (first rounds, dense gas) the first form can be too hard; the second has the same end result
                if begin is None and guest and guest.mixing_on and rounds > 1:       # the rounds have wandered to where the cold gas has no solution
                    raise NotSettled(f"hot groups and cold gas do not settle: in round {rounds} the cold gas could not be solved ({e})") from e
                if begin is None:
                    raise
                easy = rounds + 3                   # and not again in the next two rounds: a step that just succeeds can end far off
        dev[0] = deviator(s["stress"] / s["n"][:, None], s["u"], K_B / M_D2 * s["T"])
        flux[0] = 2 / M_D2 * s["q"] / s["n"][:, None]
        n[0], u[0], T[0] = s["n"], s["u"], s["T"]
        if guest and ((n[0] <= 0) | (T[0] <= 0)).any():         # a first round far from the answer: for the other groups nobody there
            bad = (n[0] <= 0) | (T[0] <= 0)
            n[0][bad], u[0][bad], T[0][bad], dev[0][bad], flux[0][bad] = 1e-14 * n0, 0, T0, 0, 0
        if rounds < 4:                              # speed points of group 0: follow its temperature at first, then keep them
            size = max(size, 1.5 * s["T"].max(), np.nanmax(T_panel))
        # what comes in from outside: without the molecules of hot groups that a wall sends back into group 0
        inflow = s["inflow"] + (entering - ((1 - zeta) * hits.sum(0)).sum()) * n0 * v0
        frac = {o: (f * s["inflow"] + (zeta * hits.sum(0))[P["label"] == ("pump" if o == "pumped" else o)].sum() * n0 * v0) / inflow for o, f in s["fractions"].items()}
        new = np.array([*frac.values()]) if imposed is None else np.concatenate([whole()[0] / n0, whole()[2] / T0])
        if guest:
            each, came_d = guest.caught(), guest.inflow().sum()
            new = np.concatenate([new, [each[P["label"] == g].sum() / came_d for g in dict.fromkeys(P["label"])], [np.log(max(guest.n.sum(0) @ w, 1e-300)), np.log(whole()[0] @ w)]])
        history.append(1.0 if old is None else np.abs(new - old).max())
        if rounds > 3 and max(history[-2:]) < tol:
            # An imposed source can be negative in places. Then there can be a second, false solution with an empty group, just as steady: only the balance tells.
            if imposed is None or not wrong():
                break
            false += 1
            if false == 5:
                raise RuntimeError(f"hot groups: steady, but not a solution ({wrong()})")
        if guest and guest.mixing_on and rounds > 24 and min(history[-10:]) > 0.05:
            raise NotSettled(f"hot groups and cold gas do not settle: still {min(history[-10:]):.0e} per round with mixing")
        late = 11 if guest is None else 41          # Anderson mixing does not go down steadily
        if rounds > late + 9 and min(history[-late:]) >= min(history[:-late]) and min(history) < 100 * tol:
            if max(history[-11:]) > 10 * tol:
                raise NotSettled(f"hot groups and cold gas do not settle: still {max(history[-11:]):.0e} per round; wider groups (ratio) may")
            warnings.warn(f"hot groups: the fractions still change by {max(history[-11:]):.0e} per round")
            break
        old = new
        hot_groups()
    else:
        raise NotSettled(f"hot groups and cold gas do not settle in {outer} rounds")
    if imposed is None and abs(sum(frac.values()) - 1) > max(3e-3, 10 * tol):
        raise RuntimeError(f"hot groups: the fractions add up to {sum(frac.values()):.4f}")
    gap, through = balance()
    if wrong():
        warnings.warn(f"hot groups: the balance does not close, do not trust this result ({wrong()})")
    elif (cut_off[gap == gap] > CUT).any():
        warnings.warn(f"hot groups: the density of group {np.nanargmax(np.where(gap == gap, cut_off, np.nan))} of {N} came out negative in places and was set to zero there, with {cut_off[gap == gap].max():.1%} of its collisions")
    ret = {g: dict(r) for g, r in s["gates"].items()}           # what leaves through the gates: group 0, then the hot groups with their own speeds
    loss, num, mom, sec, third = collide()
    for k in range(1, N):
        if not filled(k, num, sec):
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
    passed = 0.5 * M_D2 * w @ (sec[0][:, [0, 2, 3]].sum(1) - loss[0] * n[0] * (3 * K_B * T[0] / M_D2 + (u[0]**2).sum(1)))
    all_n, all_u, all_T = whole()
    return {"fractions": frac, "gates": ret, "hot_up": hot_up, "inflow": inflow, "balance": sum(frac.values()), "entering": entering * n0 * v0, "hits": hits.sum() * n0 * v0, "n": all_n, "u": all_u, "T": all_T,
            "groups": n, "energy": (lost, passed), "cold": s, "mesh": mesh, "rounds": rounds, "passes": passes, "history": history, "group_balance": gap, "through": through, "cut_off": cut_off,
            "ratio": ratio, "limits": limits, "size": size, "shares": shares, "state": (n, u, T, dev, flux)}


RATIOS = (4.0, 2.0, 2**0.5)


def error_of_ratios(change):
    """Estimated error with each of RATIOS from what the answer changed by from one to the next: Richardson extrapolation with the safety factor 1.25 of the grid convergence
    index (Roache 1994; Celik et al., J. Fluids Eng. 130 (2008) 078001) and the order that the changes show, kept between 1 and 2. RATIOS halves the step in ln(T) each time."""
    last = 1.25 * change[-1] / (np.clip(change[-2] / max(change[-1], 1e-300), 2, 4) - 1)
    return [sum(change[k:]) + last for k in range(len(change) + 1)]


def refined(s, narrowest=RATIOS[-1], widest=RATIOS[0], growth=1.5):
    """Limits of groups that are narrow where the gas passes on much energy in collisions between groups, from a solution s with even groups. The error of a group goes with
    the square of its width in ln(T) times that energy; every group gets the same share of it: width ~ (energy per ln(T))^(-1/3) (equidistribution, de Boor 1973).
    narrowest, widest: factors between the ends of a group; growth: a group is at most so much wider in ln(T) than the one below (a sudden step gave errors up to 8 %)."""
    n, u, T = s["state"][:3]
    w, N, passed = s["mesh"].area, len(n), np.zeros(len(n))
    for i in range(1, N):
        for j in range(N):
            if j != i:
                passed[i] += (pair_rate(T[i] + T[j], ((u[i] - u[j])**2).sum(1)) * n[i] * n[j] * T[i]) @ w
    low, q = np.log(s["limits"]), np.log(width(s["limits"])[1:])
    used = passed[1:] > 1e-4 * passed.sum()
    middle, density = (low + q / 2)[used], np.log(passed[1:][used] / q[used])
    end = (low + 0.75 * q)[used][-1]
    out, step = [np.log(narrowest) / 2], np.log(narrowest)
    while out[-1] < end or len(out) < 2:
        wish = np.log(narrowest) * np.exp((density.max() - np.interp(out[-1] + step / 2, middle, density)) / 3)
        step = min(wish, growth * step, np.log(widest))
        out.append(out[-1] + step)
    return np.exp(out)


def choose(geometry, mesh_size, gates, accuracy, *, T_wall=300.0, T_reflect=None, released=None, mesh=None, absorbance=None, zeta_pump=0.3, **kw):
    """What groups to use: a list of (argument for solve, estimated error), first the cheapest that is right within accuracy, then what to try if that one does not settle.
    Error of the fractions (each), the energy up through the gates (relative) and the density (rms), as far as the groups go; nan: not known.
    Measured on rough trial solutions: cells twice as large, 12 directions, tol 1e-3. The error of the groups is nearly the same there as on the fine mesh. Always with all
    three RATIOS: two can agree because the inflow falls in the same group, and say nothing. Only if the narrowest are needed, also with refined groups."""
    kw = {k: v for k, v in kw.items() if k not in ("D", "tol", "S", "S_hot", "start")}
    double = (lambda p: 2 * mesh_size(p)) if callable(mesh_size) else 2 * mesh_size
    panels, nodes, triangles, _ = build_mesh(geometry, double)
    rough = dvm.Mesh(nodes, triangles, panels, 12)
    if released is not None:
        fine = mesh.panels if mesh else build_mesh(geometry, mesh_size)[0]
        amount = np.asarray(released(fine) if callable(released) else released, float) * fine["length"]
        middle = lambda P: (P["p0"] + P["p1"]) / 2
        far = np.linalg.norm(middle(fine)[:, None] - middle(panels)[None], axis=2) + 1e9 * (fine["label"][:, None] != panels["label"][None])
        released = np.bincount(far.argmin(1), amount, len(panels["length"])) / panels["length"]

    def trial(**groups):
        with warnings.catch_warnings(record=True) as said:
            warnings.simplefilter("always")
            s = solve(geometry, double, gates, mesh=rough, tol=1e-3, T_wall=T_wall, T_reflect=T_reflect, released=released, absorbance=absorbance, zeta_pump=zeta_pump,
                      **groups, **kw)
        for w in said:                  # about this rough trial, not about the result: that is checked by itself
            warnings.warn(f"temperature groups: in a rough trial to choose the groups, so their estimated error is less certain: {str(w.message).replace(', do not trust this result', '')}"
                          if str(w.message).startswith("hot groups") else w.message)
        return s, np.array([*s["fractions"].values(), *((g["flux"] * g["energy"]).sum() for g in s["gates"].values())])

    def change(a, b):
        (s, x), (t, y) = a, b
        return float(max(np.abs(x[y != 0] / y[y != 0] - 1).max(), np.sqrt(np.average((s["n"] / t["n"] - 1)**2, weights=rough.area))))

    try:
        found = [trial(ratio=q) for q in RATIOS]
    except RuntimeError as reason:
        warnings.warn(f"temperature groups: a trial fails ({reason})")
        return [(dict(ratio=q), np.nan) for q in RATIOS[1::-1]]
    changes = [change(a, b) for a, b in zip(found, found[1:])]
    if changes[1] > changes[0]:
        warnings.warn(f"temperature groups: the answer changes by {changes[0]:.1%} and then by {changes[1]:.1%} with narrower groups: the estimated error is uncertain")
    error = error_of_ratios(changes)
    first = next((k for k, e in enumerate(error) if e < accuracy), len(RATIOS) - 1)
    options = [(dict(ratio=q), e) for q, e in zip(RATIOS, error)][first::-1]
    if first == len(RATIOS) - 1 and error[-1] < accuracy:
        limits = refined(found[1][0])
        if len(limits) <= 0.75 * len(found[-1][0]["limits"]):           # else they save less than their own trial costs
            try:
                e = change(trial(limits=limits), found[-1]) + error[-1]
            except RuntimeError:
                e = np.inf
            if e < accuracy:
                options.insert(0, (dict(limits=limits), e))
    return options


def solve_within(geometry, mesh_size, gates, *, accuracy=0.02, start=None, **kw):
    """solve with the cheapest groups that are good enough (choose). accuracy: error that the groups may add to fractions, energy through the gates and density (relative); the collision
    model itself is about 1 % off. arriving (gates molecule by molecule): their number, energy and hottest temperature count too. "group_error" in the result: the estimate, nan if not known. start: an earlier result; its groups are kept without new trials (coupling: many
    solutions close to each other), until the density of the inflow, its highest temperature, its mean energy above that of the walls, or what
    the walls release is more than 1.5 times larger or smaller than where they were chosen, or the temperature or absorbance of a wall or gate is more than 5 % different.
    One cold gas: no estimate (nan); up to 0.7 % just below 424 K."""
    walls = kw.get("T_wall", 300.0)
    coldest = min(walls.values()) if isinstance(walls, dict) else walls
    n, energy, above, top = 0.0, 0.0, 0.0, 0.0
    for v in gates.values():
        for x in ([v] if isinstance(v, dict) else v):
            T = x["T"] + HEAT * float(np.sum(np.square(x.get("V", 0.0))))
            n, energy, top = n + x["n"], energy + x["n"] * T**0.5 * coldest, max(top, T)
            above += x["n"] * T**0.5 * max(T - coldest, 0)
    single = [(*energies(a), hottest(a)) for a in (kw.get("arriving") or {}).values()]
    top = max([top] + [t for *_, t in single])
    if single:                                      # strength, and energy above that of the walls relative to the energy at the walls' temperature
        each = np.array([(w.sum(), max(w @ E / 2 - w.sum() * coldest, 0)) for E, w, _ in single]).sum(0)
        single = [each[0], each[1] / (each[0] * coldest)]
    hot = top >= 2**0.5 * coldest                   # else there are no hot groups at ratio 2

    def numbers(x):
        if x is None or callable(x):
            return repr(x), np.zeros(0)
        x = x if isinstance(x, dict) else {"": x}
        return repr([(k, np.shape(x[k])) for k in sorted(x)]), np.concatenate([np.ravel(np.asarray(x[k], float)) for k in sorted(x)] or [np.zeros(0)])

    rest = [numbers(kw.get(k, d)) for k, d in (("T_wall", 300.0), ("T_reflect", None), ("absorbance", None), ("zeta_pump", 0.3))]

    def inflow(mesh):
        free, P = kw.get("released"), mesh.panels
        free = 0.0 if free is None else float((np.asarray(free(P) if callable(free) else free) * P["length"]).sum())
        return np.array([n, top, above / energy if energy else 0.0, free, *single])

    def near(chosen, mesh):
        now, old = inflow(mesh), chosen[0]
        return len(now) == len(old) and all(a == b and np.allclose(x, y, rtol=0.05, atol=0) for (a, x), (b, y) in zip(rest, chosen[2])) and np.all((now <= 1.5 * old) & (old <= 1.5 * now))

    if not hot:
        # one gas: no groups that could be too wide. After a solution with hot groups: its groups, also for when the hot gas comes back
        chosen = start.get("chosen") if start else None
        options = [(chosen[1][0][0] if chosen else dict(ratio=2.0), np.nan)]
    elif start is not None and start.get("chosen") is not None and near(start["chosen"], start["mesh"]):
        chosen = start["chosen"]
        options = chosen[1]
    else:
        chosen = None
        options = choose(geometry, mesh_size, gates, accuracy, **kw)
    name = lambda groups: f"ratio {groups['ratio']:.2f}" if "ratio" in groups else f"{len(groups['limits'])} refined groups"
    while True:
        try:
            s = solve(geometry, mesh_size, gates, start=start, **options[0][0], **kw)
            break
        except RuntimeError as reason:
            if len(options) == 1:
                if start is None:
                    raise
                warnings.warn(f"temperature groups: {name(options[0][0])} fails from the earlier result ({reason}); once more from nothing")
                start = None
                continue
            warnings.warn(f"temperature groups: {name(options[0][0])} fails ({reason}); {name(options[1][0])} instead")
            options, start = options[1:], None
    if hot and (chosen is None or options is not chosen[1]):
        chosen = (inflow(s["mesh"]), options, rest)
    groups, error = options[0]
    if hot and not error < accuracy:
        warnings.warn(f"temperature groups: estimated error {error:.1%} with {name(groups)}, {accuracy:.1%} was asked")
    return {**s, "group_error": error, "chosen": chosen}
