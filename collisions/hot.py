"""Hot molecules coming down through the gates into cold gas, as a gas of their own.

BGK and Shakhov relax every molecule towards one Maxwellian at the local mean. A few very hot molecules then heat and drag all the cold gas around them, which
real pair collisions do not do (docs/research/2026-12-24-hot-molecules-collision-model.md). Here the gas has two parts:
  hot   what came in hotter than T_hot, until its first wall hit;
  cold  all the rest, and everything a wall re-emits.
Collisions inside each part: BGK or Shakhov. Between the parts: the BGK model for mixtures with one Maxwellian per pair of gases of Bobylev, Bisi, Groppi, Spiga,
Potapenko, Kinet. Relat. Models 11 (2018) 1377 (equations 14-16 of arXiv 2505.19735), for equal masses and isotropic scattering: a molecule of either part goes to
the Maxwellian with the mean velocity of the two and the temperature that keeps the energy of the pair; rate = g Q(g) at their mean relative speed g.
Nothing is fitted. pairs=False leaves out the collisions of the hot part: right if its free path is much longer than the room.
"""
import numpy as np

from collisions import dvm
from collisions.gas import rate_d2
from radiosity.constants import K_B, M_D2
from radiosity.gatesource import complete_absorbance
from radiosity.mesh import build_mesh
from radiosity.solver import panel_zeta

EV = 1.602176634e-19
# Momentum transfer cross section of H2 with H2 at rest [m^2] against the energy of the moving molecule [eV]: Phelps, J. Phys. Chem. Ref. Data 19 (1990) 653, Table 10.
# Measured below 0.3 eV (from the viscosity) and above 1 keV, interpolated by Phelps in between. D2: the same at the same energy.
ENERGY = np.array([.1, .1334, .1778, .237, .316, .422, .562, .75, 1, 1.334, 1.778, 2.371, 3.162, 4.217, 5.623, 7.5, 10, 13.34, 17.78, 23.7, 31.6, 42.1, 56.2, 75, 100, 133.4, 177.8, 237, 316, 422, 562, 750, 1000])
CROSS = 1e-20 * np.array([19.8, 18.9, 18.2, 17.4, 16.6, 15.6, 14.7, 13.6, 12.5, 11.4, 10.35, 9.43, 8.25, 7.15, 6.15, 5.15, 4.25, 3.43, 2.68, 2.1, 1.59, 1.19, .87, .63, .445, .315, .212, .136, .088, .055, .034, .0202, .0114])


def pair_rate(g):
    """g Q(g) [m^3/s] at relative speed g [m/s]."""
    return g * np.exp(np.interp(np.log(0.5 * M_D2 * np.maximum(g, 1.0)**2 / EV), np.log(ENERGY), np.log(CROSS)))


def _self_rate():
    """T [K] -> BGK rate [m^3/s] with the viscosity of isotropic scattering with CROSS: half the mean of g Q(g), weight y^6 exp(-y^2), y = g / sqrt(4 k T / m)."""
    y = np.linspace(0.01, 6, 600)
    w, T = y**6 * np.exp(-y * y), np.geomspace(200, 1e6, 100)
    r = [0.5 * w @ pair_rate(y * np.sqrt(4 * K_B * t / M_D2)) / w.sum() for t in T]
    return lambda t: np.interp(np.log(t), np.log(T), r)


self_rate = _self_rate()


def solve(geometry, mesh_size, gates, *, T_hot=2000.0, pairs=True, rate=rate_d2, zeta_pump=0.3, absorbance=None, released=None, D=48, S=None, S_hot=28,
          mesh=None, tol=1e-5, outer=40, **kw):
    """As dvm.solve (accelerate is on). "fractions" are of the whole inflow; "n", "T" of both parts together; "hot": density of the hot part [1/m^3]; "energy": [W/m] lost by the hot part, given to the cold;
    "cold": the result of dvm.solve for the cold part; "rounds": how often the two parts were solved in turn, until the fractions change less than tol."""
    if mesh is None:
        panels, nodes, triangles, _ = build_mesh(geometry, mesh_size)
        mesh = dvm.Mesh(nodes, triangles, panels, D)
    P, T0 = mesh.panels, 300.0
    v0, w = np.sqrt(2 * K_B * T0 / M_D2), mesh.area
    gas = {g: [v] if isinstance(v, dict) else list(v) for g, v in gates.items()}
    hot = {g: [x for x in v if x["T"] > T_hot] for g, v in gas.items()}
    cold = {g: [x for x in v if x["T"] <= T_hot] for g, v in gas.items()}
    zeta = panel_zeta(P, zeta_pump, complete_absorbance(P, absorbance, zeta_pump))
    own = np.zeros(mesh.B) if released is None else np.asarray(released(P) if callable(released) else released, float)
    n0 = max([sum(x["n"] for x in v) for v in hot.values()] + [1.0])
    T_top = max([x["T"] for v in hot.values() for x in v], default=T0)
    c, q, ref = dvm.speeds(S_hot, T_top / T0)
    gin = dvm.incoming(mesh, hot, c, ref, n0, T0)[1]
    nothing, shape = np.zeros(mesh.B), np.zeros((mesh.B, S_hot, 2))
    N = np.stack([P["p1"][:, 1] - P["p0"][:, 1], P["p0"][:, 0] - P["p1"][:, 0]], 1)
    entering = (mesh.w * np.einsum("bd,bds,s->", np.clip(-(N @ np.stack([mesh.ex, mesh.ey])), 0, None), gin[..., 0], q * c)) * n0 * v0
    sweep = lambda src, sig, **k: mesh.sweep(dvm.limited(src), nothing, shape, sig, c, q, True, gin, None, 1.0, ref, **k)
    start = np.zeros((mesh.K, 3, 6))
    start[..., 0] = 1.0
    m_hot, hits, heat_out = sweep(start, np.zeros(mesh.K))
    s, old, pair = None, None, {}
    for rounds in range(1, outer + 1):
        s = dvm.solve(geometry, mesh_size, cold, rate=rate, zeta_pump=zeta_pump, absorbance=absorbance, released=own + (1 - zeta) * hits * n0 * v0 / P["length"],
                      mesh=mesh, D=D, S=S or (28 if pair else None), accelerate=True, start=s, T_max=T_top / 2 if pair else None, **pair, **kw)
        total = s["inflow"] + (zeta * hits).sum() * n0 * v0
        out = {o: (f * s["inflow"] + (zeta * hits)[P["label"] == ("pump" if o == "pumped" else o)].sum() * n0 * v0) / total for o, f in s["fractions"].items()}
        new = np.array([*out.values()])
        if not pairs or entering == 0 or (old is not None and np.abs(new - old).max() < tol):
            break
        old = new
        for _ in range(500):                        # hot part in the given cold gas: few collisions, so plain iteration settles quickly
            m = dvm.limited(m_hot).mean(1)
            nh = np.maximum(m[:, 0], 1e-12)
            uh = m[:, 1:3] / nh[:, None]
            Th = T0 * np.maximum(1 + m[:, 3] / nh - 2 / 3 * (uh**2).sum(1), 0.05)
            uh = uh * v0
            slip = ((s["u"] - uh)**2).sum(1)
            r = pair_rate(np.sqrt(3 * K_B * (s["T"] + Th) / M_D2 + slip))
            u, T = (s["u"] + uh) / 2, (s["T"] + Th) / 2 + M_D2 * slip / (12 * K_B)
            among, across = self_rate(Th) * nh * n0 / v0, r * s["n"] / v0
            m_new, hits, heat_out = sweep(m_hot, among + across, mix=across / (among + across), other=np.column_stack([u / v0, T / T0]).copy())
            done = np.linalg.norm(m_new - m_hot) < 0.1 * tol * np.linalg.norm(m_hot)
            m_hot = m_new
            if not np.isfinite(hits).all():
                raise RuntimeError("hot part: no finite solution")
            if done:
                break
        pair = dict(partner=(r * nh * n0, u, T))
    else:
        raise RuntimeError(f"hot and cold part do not settle in {outer} rounds")
    # energy per second and metre [W/m] that the hot part loses on its way (in through the gates minus arriving), and that the collisions give to the cold gas: must be equal
    unit, given = 0.5 * M_D2 * v0**3 * n0, 0.0
    lost = unit * (mesh.w * np.einsum("bd,bdsk,sk->", np.clip(-(N @ np.stack([mesh.ex, mesh.ey])), 0, None), gin, np.stack([q * c**3, q * c], 1)) - heat_out.sum())
    if pair:
        r_c, u_c, T_c = pair["partner"]
        given = w @ (r_c * s["n"] * (1.5 * K_B * (T_c - s["T"]) + 0.5 * M_D2 * ((u_c**2).sum(1) - (s["u"]**2).sum(1))))
    m = dvm.limited(m_hot).mean(1)
    nh = m[:, 0] * n0
    uh = m[:, 1:3] / np.maximum(m[:, :1], 1e-12) * v0
    Th = T0 * (1 + m[:, 3] / np.maximum(m[:, 0], 1e-12)) - M_D2 * (uh**2).sum(1) / (3 * K_B)
    n = s["n"] + nh
    u = (s["n"][:, None] * s["u"] + nh[:, None] * uh) / n[:, None]
    T = (s["n"] * s["T"] + nh * Th + M_D2 / (3 * K_B) * (s["n"] * ((s["u"] - u)**2).sum(1) + nh * ((uh - u)**2).sum(1))) / n
    return {"fractions": out, "inflow": total, "balance": sum(out.values()), "entering": entering, "hits": hits.sum() * n0 * v0, "n": n, "T": T, "u": u, "hot": nh, "energy": (lost, given),
            "path": s["n"] @ w / (s["n"] @ (w * s["n"])) / np.interp(np.log(2 * K_B * T_top / EV), np.log(ENERGY), CROSS), "cold": s, "mesh": mesh, "rounds": rounds}
