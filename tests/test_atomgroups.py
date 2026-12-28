"""D atoms in temperature groups next to D2 in temperature groups (collisions/atomgroups.py, atoms.solve(ratio=...))."""
import shutil

import numpy as np
import pytest

if shutil.which("gcc") is None:
    pytest.skip("needs gcc", allow_module_level=True)
from collisions import atomgroups, atoms, dvm, groups
from collisions.atoms import M_D, M_D2, Reflection
from collisions.gas import pair_rate
from collisions.groups import limits_of, times
from radiosity.constants import K_B
from radiosity.geometry import box_geometry
from radiosity.mesh import build_mesh

GEO, K = box_geometry(), 40
D_IN = {"gate1": [{"n": 2e18, "T": 20000.0}], "gate2": [{"n": 2e18, "T": 2000.0}]}
D2_IN = {"gate1": [{"n": 1e19, "T": 900.0}], "gate2": [{"n": 1.5e19, "T": 300.0}]}


@pytest.fixture(scope="module")
def mesh():
    panels, nodes, triangles, _ = build_mesh(GEO, 0.06)
    return dvm.Mesh(nodes, triangles, panels, 16)


def state(rng, m, T):
    """n, u, T, dev, heat of len(T) groups in K cells, far from equilibrium"""
    T = np.asarray(T, float)[:, None] * np.ones(K)
    v = np.sqrt(K_B * T / m)[..., None]
    return [1e18 * (1 + 9 * rng.random(T.shape)), 0.5 * v * rng.normal(size=(*T.shape, 2)), T, 0.1 * v**2 * rng.normal(size=(*T.shape, 3)), 0.3 * v**3 * rng.normal(size=(*T.shape, 2))]


def of_made(num, mom, sec, third):
    """velocity, k T / m, dev and heat of all that is made, groups together"""
    n, x, c, h = (y.sum(0) for y in (num, mom, sec, third))
    x, c, h = x / n[:, None], c / n[:, None], h / n[:, None]
    c = c - np.stack([x[:, 0]**2, x[:, 0] * x[:, 1], x[:, 1]**2, 0 * n], 1)
    t = c[:, [0, 2, 3]].sum(1) / 3
    return x, t, c[:, :3] - t[:, None] * np.array([1.0, 0, 1]), h - x * ((x**2).sum(1) + 3 * t)[:, None] - 2 * times(c, x)


@pytest.mark.parametrize("N", [1, 8])
def test_all_products_together_are_those_of_the_model_without_groups(N):
    """However the products are divided over the groups, their sum is what atoms.Pair says: velocity, temperature, stress and heat flux."""
    rng = np.random.default_rng(1)
    one, two = state(rng, M_D, [9000.0]), state(rng, M_D2, [700.0])
    a, b = [x[0] for x in one], [x[0] for x in two]
    meet, limits = atoms.Rates("real").meet, limits_of(2.0, N) if N > 1 else np.zeros(0)
    x, r6, r8 = (y[0, 0] for y in atomgroups.meeting(meet, one[1:3], two[1:3]))
    for (m, k, self, other), after in zip(((M_D, M_D2, one, two), (M_D2, M_D, two, one)), meet(a, b)):
        made = atomgroups.nothing(N, K)
        atomgroups.products(made, m, k, (x * a[0] * b[0])[None, None], self, other, np.full(K, 300.0), limits, atomgroups.correction(m, k, r6, r8)[None, None])
        u, t, dev, heat = of_made(*made)
        np.testing.assert_allclose(made[0].sum(0), x * a[0] * b[0], rtol=1e-12)
        np.testing.assert_allclose(u, after[1], atol=1e-10 * np.abs(after[1]).max())
        np.testing.assert_allclose(t * m / K_B, after[2], rtol=1e-12)
        np.testing.assert_allclose(dev, after[3], atol=1e-10 * np.abs(after[3]).max())
        np.testing.assert_allclose(heat, after[4], atol=1e-10 * np.abs(after[4]).max())


def test_equal_masses_as_the_groups_of_molecules():
    """For equal masses products.c is groups.exchange, group by group."""
    N, limits = 6, limits_of(2.0, 6)
    n, u, T, dev, heat = state(np.random.default_rng(2), M_D2, 300 * 2.0**np.arange(N))
    x = pair_rate(T[:, None] + T[None], ((u[:, None] - u[None])**2).sum(-1))
    x[range(N), range(N)] = 0
    made = atomgroups.nothing(N, K)
    atomgroups.products(made, M_D2, M_D2, x * n[:, None] * n[None], (n, u, T, dev, heat), (n, u, T, dev, heat), T[0], limits)
    # groups.exchange also has the collisions inside groups 1, 2, ...: they keep number, momentum and energy of the group
    _, num, mom, sec, _ = groups.exchange(n, u, T, limits, dev, heat)
    np.testing.assert_allclose(made[0][0], num[0], rtol=1e-12)
    np.testing.assert_allclose(made[1][0], mom[0], rtol=1e-9)
    np.testing.assert_allclose(made[2][0], sec[0], rtol=1e-9)
    own = np.stack([groups.self_rate(T[j]) * n[j]**2 for j in range(1, N)])
    np.testing.assert_allclose(made[0][1:] + own, num[1:], rtol=1e-12)
    np.testing.assert_allclose(made[1][1:] + own[..., None] * u[1:], mom[1:], rtol=1e-9, atol=1e-9 * np.abs(mom).max())


@pytest.mark.parametrize("wall", [None, Reflection(fixed=(0.5, 0.6))])
def test_nuclei_momentum_and_energy(mesh, wall):
    s = atoms.solve(GEO, 0.06, D2_IN, atoms=D_IN, reflection=wall, mesh=mesh, ratio=2.0, tol=1e-5)
    assert s["balance"] == pytest.approx(1, abs=2e-4)
    lost, got = s["exchange"]["energy"]
    assert lost > 0 and got == pytest.approx(lost, rel=1e-10)
    np.testing.assert_allclose(*s["exchange"]["momentum"], atol=1e-10 * np.abs(s["exchange"]["momentum"][0]).max())
    a = s["atoms"]
    # the gas is a solution group by group, and what the walls and gates see is what the D give to the D2
    assert np.nanmax(np.abs(a["group_balance"])) < 1e-3 and np.nanmax(np.abs(s["molecules"]["group_balance"])) < 1e-3
    assert (a["energy_in"] + a["energy_emitted"] - a["energy_arrive"]).sum() == pytest.approx(lost, rel=5e-3)


def test_thin_gas_as_without_collisions(mesh):
    thin = lambda gates: {g: [{**x, "n": 1e-5 * x["n"]} for x in v] for g, v in gates.items()}
    wall = Reflection(fixed=(0.5, 0.6))
    a = atoms.solve(GEO, 0.06, thin(D2_IN), atoms=thin(D_IN), reflection=wall, mesh=mesh, ratio=2.0, tol=1e-5)
    b = atoms.solve(GEO, 0.06, thin(D2_IN), atoms=thin(D_IN), reflection=wall, mesh=mesh, collisions="none")
    for g in ("pumped", "gate1", "gate2"):
        assert a["D"][g] == pytest.approx(b["D"][g], rel=2e-3) and a["D2"][g] == pytest.approx(b["D2"][g], rel=1e-3)
    w = mesh.area
    assert a["atoms"]["n"] @ w == pytest.approx(b["atoms"]["n"] @ w, rel=3e-3) and a["n"] @ w == pytest.approx(b["n"] @ w, rel=1e-3)


@pytest.mark.parametrize("pairs", [("D-D2",), ("D-D2", "D-D"), ("D2-D2", "D-D2")])
def test_some_of_the_collisions_with_a_gate_that_brings_only_hot_molecules(mesh, pairs):
    s = atoms.solve(GEO, 0.06, D2_IN, atoms=D_IN, reflection=Reflection(fixed=(0.5, 0.6)), mesh=mesh, ratio=2.0, tol=1e-4, pairs=pairs)
    assert s["balance"] == pytest.approx(1, abs=2e-3) and np.isfinite(s["T"]).all() and np.isfinite(s["atoms"]["T"]).all()


def test_a_trace_of_atoms_changes_nothing(mesh):
    """The D2 then is what the standard model without D gives, with the same groups."""
    trace = {g: [{**x, "n": 1e-6 * x["n"]} for x in v] for g, v in D_IN.items()}
    s = atoms.solve(GEO, 0.06, D2_IN, atoms=trace, mesh=mesh, ratio=2.0, tol=1e-5)
    b = groups.solve(GEO, 0.06, D2_IN, mesh=mesh, limits=s["limits"], tol=1e-5)
    for g, x in b["fractions"].items():
        assert s["molecules"]["fractions"][g] == pytest.approx(x, abs=2e-4)
    np.testing.assert_allclose(s["n"], b["n"], rtol=1e-3)


def test_cold_gas_needs_no_groups(mesh):
    cold = {g: [{"n": 1e18, "T": 300.0}] for g in D_IN}
    a, b = (atoms.solve(GEO, 0.06, {g: [{"n": 1e19, "T": 300.0}] for g in D_IN}, atoms=cold, mesh=mesh, **kw) for kw in (dict(ratio=2.0), {}))
    assert a["fractions"] == b["fractions"]


def test_what_does_not_go(mesh):
    with pytest.raises(ValueError, match="only for"):
        atoms.solve(GEO, 0.06, D2_IN, atoms=D_IN, mesh=mesh, ratio=2.0, collisions="eirene")


# ---------------------------------------------------------------- atoms and molecules that come in one by one
def drawn(mesh, gate, mass, T, n, N, seed):
    """N particles of gas at rest that cross a gate"""
    P, rng = mesh.panels, np.random.default_rng(seed)
    k = np.flatnonzero(P["label"] == gate)
    e, normal = P["p1"][k[0]] - P["p0"][k[0]], P["normal"][k[0]]
    e /= np.hypot(*e)
    x = np.concatenate([P["p0"][k], P["p1"][k]])
    a, b, s = x[(x @ e).argmin()], x[(x @ e).argmax()], np.sqrt(K_B * T / mass)
    v = s * np.sqrt(-2 * np.log(1 - rng.random(N)))[:, None] * normal + s * rng.normal(size=N)[:, None] * e
    return {"place": a + rng.random(N)[:, None] * (b - a), "velocity": np.column_stack([v, s * rng.normal(size=N)]), "strength": np.full(N, n * s / np.sqrt(2 * np.pi) * np.hypot(*(b - a)) / N)}


def test_inflow_of_atoms_one_by_one_keeps_everything(mesh):
    a = drawn(mesh, "gate1", M_D, 20000.0, 1e18, 3000, 3)
    a["velocity"][0] *= 3
    s = atomgroups.AtomGroups(mesh, {"gate1": [atoms.as_gas(mesh, "gate1", a, M_D)]}, zeta=np.zeros(mesh.B), reflection=None, rates=atoms.Rates("real"), pairs=atoms.PAIRS, arriving={"gate1": a})
    s.begin(300.0, limits_of(2.0, 9))
    flux, energy, momentum = 0.0, 0.0, np.zeros(2)
    for g in s.parts:
        y = g.gate * (g.q * g.c) * g.into[:, :, None] * g.n0 * g.v0
        flux, energy = flux + y.sum(), energy + (y * g.v2).sum() * g.v0**2
        momentum = momentum + np.stack([mesh.ex, mesh.ey]) @ (y * g.c).sum((0, 2)) * g.v0
    w, v = a["strength"], a["velocity"]
    assert flux == pytest.approx(w.sum(), rel=1e-10) and energy == pytest.approx(w @ (v**2).sum(1), rel=1e-10)
    np.testing.assert_allclose(momentum, w @ v[:, :2], rtol=1e-9)


@pytest.mark.parametrize("ratio", [None, 2.0])
def test_atoms_and_molecules_one_by_one_as_the_gas_they_are_drawn_from(mesh, ratio):
    came = [{g: drawn(mesh, g, m, x[g][0]["T"], x[g][0]["n"], 20000, 5 + i) for i, g in enumerate(x)} for m, x in ((M_D, D_IN), (M_D2, D2_IN))]
    a = atoms.solve(GEO, 0.06, {}, arriving=came[1], arriving_atoms=came[0], mesh=mesh, ratio=ratio, tol=1e-4)
    b = atoms.solve(GEO, 0.06, D2_IN, atoms=D_IN, mesh=mesh, ratio=ratio, tol=1e-4)
    assert a["balance"] == pytest.approx(1, abs=2e-3)
    assert a["inflow"] == pytest.approx(b["inflow"], rel=5e-3)
    for g, x in b["fractions"].items():
        assert a["fractions"][g] == pytest.approx(x, rel=0.015)
    w = mesh.area
    assert a["n"] @ w == pytest.approx(b["n"] @ w, rel=0.02) and a["atoms"]["n"] @ w == pytest.approx(b["atoms"]["n"] @ w, rel=0.02)
