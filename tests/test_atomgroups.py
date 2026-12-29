"""D atoms in temperature groups next to D2 in temperature groups (collisions/atomgroups.py, atoms.solve(ratio=...))."""
import shutil
import warnings

import numpy as np
import pytest

if shutil.which("gcc") is None:
    pytest.skip("needs gcc", allow_module_level=True)
from collisions import atomgroups, atoms, dvm, groups
from collisions.atoms import M_D, M_D2, Reflection
from collisions.gas import pair_rate
from collisions.groups import limits_of, times
from radiosity.constants import K_B
from radiosity.gatesource import inflow_per_length
from radiosity.geometry import box_geometry
from radiosity.mesh import build_mesh

GEO, K = box_geometry(), 40
D_IN = {"gate1": [{"n": 2e18, "T": 20000.0}], "gate2": [{"n": 2e18, "T": 2000.0}]}
D_IN_PARTS = {g: [{**x, "V": np.zeros(3)} for x in v] for g, v in D_IN.items()}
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


@pytest.mark.parametrize("seen", [False, True])
@pytest.mark.parametrize("N", [1, 8])
def test_all_products_together_are_those_of_the_model_without_groups(N, seen):
    """However the products are divided over the groups, their sum is what atoms.Pair says: velocity, temperature, stress and heat flux."""
    rng = np.random.default_rng(1)
    one, two = state(rng, M_D, [9000.0]), state(rng, M_D2, [700.0])
    a, b = [x[0] for x in one], [x[0] for x in two]
    flow = 2000 * rng.normal(size=(K, 2)) if seen else None
    meet, limits = atoms.Rates("real").meet, limits_of(2.0, N) if N > 1 else np.zeros(0)
    x, r6, r8 = (y[0, 0] for y in atomgroups.meeting(meet, one[1:3], two[1:3]))
    for (m, k, self, other), after in zip(((M_D, M_D2, one, two), (M_D2, M_D, two, one)), meet(a, b)):
        made = atomgroups.nothing(N, K)
        atomgroups.products(made, m, k, (x * a[0] * b[0])[None, None], self, other, np.full(K, 300.0), limits, atomgroups.correction(m, k, r6, r8)[None, None], flow)
        u, t, dev, heat = of_made(*made)
        np.testing.assert_allclose(made[0].sum(0), x * a[0] * b[0], rtol=1e-12)
        np.testing.assert_allclose(u, after[1], atol=1e-10 * np.abs(after[1]).max())
        np.testing.assert_allclose(t * m / K_B, after[2], rtol=1e-12)
        np.testing.assert_allclose(dev, after[3], atol=1e-10 * np.abs(after[3]).max())
        np.testing.assert_allclose(heat, after[4], atol=1e-10 * np.abs(after[4]).max())


@pytest.mark.parametrize("seen", [False, True])
def test_equal_masses_as_the_groups_of_molecules(seen):
    """For equal masses products.c is groups.exchange, group by group: sorted by temperature alone whatever the flows are, sorted by energy if all groups flow together with the coldest one."""
    N, limits = 6, limits_of(2.0, 6)
    n, u, T, dev, heat = state(np.random.default_rng(2), M_D2, 300 * 2.0**np.arange(N))
    if seen:
        u[:] = 4 * u[-1]
    x = pair_rate(T[:, None] + T[None], ((u[:, None] - u[None])**2).sum(-1))
    x[range(N), range(N)] = 0
    made = atomgroups.nothing(N, K)
    atomgroups.products(made, M_D2, M_D2, x * n[:, None] * n[None], (n, u, T, dev, heat), (n, u, T, dev, heat), T[0], limits, flow=u[0] if seen else None)
    # groups.exchange also has the collisions inside groups 1, 2, ...: they keep number, momentum and energy of the group
    _, num, mom, sec, _ = groups.exchange(n, u, T, limits, dev, heat)
    np.testing.assert_allclose(made[0][0], num[0], rtol=1e-12)
    np.testing.assert_allclose(made[1][0], mom[0], rtol=1e-9)
    np.testing.assert_allclose(made[2][0], sec[0], rtol=1e-9)
    own = np.stack([groups.self_rate(T[j]) * n[j]**2 for j in range(1, N)])
    np.testing.assert_allclose(made[0][1:] + own, num[1:], rtol=1e-12)
    np.testing.assert_allclose(made[1][1:] + own[..., None] * u[1:], mom[1:], rtol=1e-9, atol=1e-9 * np.abs(mom).max())


def sorted_products(m, k, one, two, T0, limits, flow):
    made = atomgroups.nothing(len(limits) + 1, K)
    atomgroups.products(made, m, k, np.ones((len(one[0]), len(two[0]), K)), one, two, T0, limits, flow=flow)
    return made


@pytest.mark.parametrize("m, k", [(M_D, M_D2), (M_D2, M_D), (M_D, M_D)])
def test_products_go_by_their_energy(m, k):
    """Every group gets products whose mean energy, seen from the coldest gas, lies in its range; for every observer the same; and the parts are those of the straight line between the energies at s = 0 and 1."""
    rng, T0 = np.random.default_rng(4), np.full(K, 300.0)
    one, two, u0, limits = state(rng, m, [40000.0]), state(rng, k, [400.0]), 500 * rng.normal(size=(K, 2)), limits_of(2.0, 9)
    one[1] *= 3                                                     # flow energy as large as the heat, and more
    num, mom, sec, _ = made = sorted_products(m, k, one, two, T0, limits, u0)
    n = np.maximum(num, 1e-300)
    energy = m / (3 * K_B) * (sec[..., [0, 2, 3]].sum(-1) / n - 2 * (mom * u0).sum(-1) / n + (u0**2).sum(-1)) / T0
    low, top = np.append(0.0, limits)[:, None], np.append(limits, np.inf)[:, None]
    assert ((num < 1e-12) | (energy > low * (1 - 1e-9)) & (energy < top * (1 + 1e-9))).all() and (num > 0.01).any(1).sum() > 2
    a, b = k / (m + k), m / (m + k)
    first = m / (3 * K_B) * ((one[1][0] - u0)**2).sum(-1) + one[2][0]
    last = one[2][0] - 4 * a * b * (one[2][0] - two[2][0]) + m / (3 * K_B) * (((b - a) * one[1][0] + 2 * a * two[1][0] - u0)**2).sum(-1)
    parts = [np.clip((x * T0 - last) / (first - last), 0, 1) for x in (low, np.minimum(top, 1e9))]
    np.testing.assert_allclose(num, parts[1] - parts[0], atol=1e-10)
    shift = np.array([3000.0, -7000.0])
    moved = [[x[0], x[1] + shift, *x[2:]] for x in (one, two)]
    np.testing.assert_allclose(sorted_products(m, k, *moved, T0, limits, u0 + shift)[0], num, atol=1e-9)


def test_gas_in_equilibrium_with_the_coldest_stays_there_and_a_stream_keeps_its_group():
    limits, T0, still = limits_of(2.0, 6), np.full(K, 300.0), [np.zeros((1, K, 3)), np.zeros((1, K, 2))]
    gas = lambda T, v: [np.ones((1, K)), np.full((1, K, 2), v / 2**0.5), np.full((1, K), T), *still]
    fast = gas(300.0, 4000.0)                       # faster than sound, D and D2 together
    num = sorted_products(M_D, M_D2, fast, fast, T0, limits, fast[1][0])[0]
    np.testing.assert_allclose(num[0], 1)
    # half of a Maxwellian of 8000 K that has just come through a gate: flow energy and heat together make 8000 K, group 5; its heat alone is of group 4. After meeting itself it is still that gas
    # (a part goes to the neighbours: products are spread over at least the width of a group)
    v = (2 * K_B * 8000 / np.pi / M_D)**0.5
    stream = gas(8000 - M_D * v**2 / (3 * K_B), v)
    assert stream[2][0, 0] < limits[4] * 300 < 8000
    by_energy, by_temperature = (sorted_products(M_D, M_D, stream, stream, T0, limits, x)[0] for x in (np.zeros((K, 2)), None))
    assert by_energy[5].min() > 0.65 and by_temperature[5].max() < 0.45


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


@pytest.mark.parametrize("ratio", [None, 2.0])
def test_a_beam_of_atoms_brings_what_it_should(mesh, ratio):
    """15 000 m/s, 2000 K, slanted: 13 % was lost with 4 angles out of the plane."""
    x = {"n": 1e17, "T": 2000.0, "V": np.array([6000.0, -13700.0, 0.0])}
    s = atoms.solve(GEO, 0.06, D2_IN, atoms={"gate1": [x]}, collisions="real" if ratio else "none", mesh=mesh, ratio=ratio, tol=1e-4)
    length = mesh.panels["length"][mesh.panels["label"] == "gate1"].sum()
    assert s["atoms"]["inflow"].sum() == pytest.approx(inflow_per_length({**x, "T": 4000.0}, np.array([0.0, -1.0])) * length, rel=2e-3)      # D of T has the speeds of D2 of 2 T
    assert atoms.angles_needed(D_IN_PARTS) == 4
    assert s["balance"] == pytest.approx(1, abs=2e-4)               # D2 hit by the beam: 1e-3 was lost while its groups had the speeds of gas at rest only


def test_the_second_way_to_the_solution_gives_the_same(mesh, monkeypatch):
    """Where rounds with mixing wander (near a fluid), atoms.solve goes over to many sweeps per round without it."""
    first = atoms.solve(GEO, 0.06, D2_IN, atoms=D_IN, mesh=mesh, ratio=2.0)
    ways, usual = [], groups.solve

    def solve(*a, guest, **kw):
        ways.append(guest.passes)
        if guest.mixing_on:
            raise groups.NotSettled("hot groups and cold gas do not settle: for this test")
        return usual(*a, guest=guest, **kw)
    monkeypatch.setattr(groups, "solve", solve)
    with pytest.warns(UserWarning, match="did not settle .*for this test.*30 sweeps"):
        second = atoms.solve(GEO, 0.06, D2_IN, atoms=D_IN, mesh=mesh, ratio=2.0)
    assert ways == [4, 30] and first["mixing"] and not second["mixing"]
    for g, f in first["fractions"].items():
        assert second["fractions"][g] == pytest.approx(f, abs=2e-4)
    assert mesh.area @ second["atoms"]["n"] == pytest.approx(mesh.area @ first["atoms"]["n"], rel=1e-3)


def test_other_errors_do_not_start_the_second_way(mesh, monkeypatch):
    ways = []

    def solve(*a, guest, **kw):
        ways.append(guest.passes)
        raise RuntimeError("something else")
    monkeypatch.setattr(groups, "solve", solve)
    with pytest.raises(RuntimeError, match="something else"):
        atoms.solve(GEO, 0.06, D2_IN, atoms=D_IN, mesh=mesh, ratio=2.0)
    assert ways == [4]


def test_rounds_that_wander_until_the_cold_gas_has_no_solution_did_not_settle(mesh, monkeypatch):
    """So it goes in rev5 with triangles of 50 mm. In the first round it is another error: there nothing has wandered yet."""
    class Dvm:
        calls, bad = 0, ()

        def __getattr__(self, name):
            return getattr(dvm, name)

        def solve(self, *a, **kw):
            self.calls += 1
            if self.calls in self.bad:
                raise RuntimeError("Newton step fails")
            return dvm.solve(*a, **kw)
    fake = Dvm()
    monkeypatch.setattr(groups, "dvm", fake)
    fake.bad = (2, 3, 4)                                            # the three tries of the second round
    with pytest.warns(UserWarning, match="in round 2 .*Newton step fails"):
        s = atoms.solve(GEO, 0.06, D2_IN, atoms=D_IN, mesh=mesh, ratio=2.0, tol=1e-3)
    assert not s["mixing"]
    fake.calls, fake.bad = 0, range(1, 9)
    with pytest.raises(RuntimeError, match="^Newton step fails"):
        atoms.solve(GEO, 0.06, D2_IN, atoms=D_IN, mesh=mesh, ratio=2.0, tol=1e-3)
    assert fake.calls <= 3


def test_dense_gas_gives_a_warning_and_the_same_numbers(mesh, monkeypatch):
    """Knudsen number of D2 below 0.05. Here the limit is moved, because gas that dense takes minutes."""
    def run():
        with warnings.catch_warnings(record=True) as said:
            warnings.simplefilter("always")
            s = atoms.solve(GEO, 0.06, D2_IN, atoms=D_IN, mesh=mesh, ratio=2.0)
        return s, [str(x.message) for x in said if "Knudsen" in str(x.message)]
    thin, nothing = run()
    assert atoms.KN_TESTED == 0.05 < thin["knudsen"] < 1 and not nothing
    monkeypatch.setattr(atoms, "KN_TESTED", 1.01 * thin["knudsen"])
    dense, said = run()
    assert len(said) == 1 and "not tested" in said[0]
    np.testing.assert_array_equal(dense["n"], thin["n"])
    np.testing.assert_array_equal(dense["atoms"]["n"], thin["atoms"]["n"])


def test_knudsen_number():
    """Free path of D2 alone at rest, worked out by hand; the room is a square of side 0.5 m, and the denser half counts."""
    area, T = np.full(4, 0.0625), np.full(4, 300.0)
    s, a = {"n": np.array([1e20, 1e20, 1e20, 1e18]), "T": T}, {"n": np.full(4, 1e10), "T": T}
    path = np.sqrt(8 * K_B * 300 / np.pi / M_D2) / (1e20 * pair_rate(600.0, 0.0))
    rates = atoms.Rates("real")
    assert atoms.knudsen(area, a, s, rates, atoms.PAIRS) == pytest.approx(path / 0.5, rel=1e-6)
    assert atoms.knudsen(area, {"n": np.full(4, 1e20), "T": T}, s, rates, atoms.PAIRS) < 0.9 * path / 0.5
    assert atoms.knudsen(area, a, s, rates, ("D-D",)) == np.inf


def test_angles_for_atoms_that_come_in_one_by_one(mesh, monkeypatch):
    """Two angles per atom make the stream 3 to 4 % too dense if there are only 4. With groups more are taken, without groups still 4."""
    came = {"gate1": drawn(mesh, "gate1", M_D, 20000.0, 2e18, 5000, 3)}
    assert atoms.angles_for_single(came) > 4
    used, usual = [], atomgroups.AtomGroups.__init__

    def init(self, *a, P=4, **kw):
        used.append(P)
        usual(self, *a, P=P, **kw)
    monkeypatch.setattr(atomgroups.AtomGroups, "__init__", init)
    atoms.solve(GEO, 0.06, D2_IN, arriving_atoms=came, mesh=mesh, ratio=2.0, tol=1e-3)
    atoms.solve(GEO, 0.06, D2_IN, arriving_atoms=came, mesh=mesh, ratio=2.0, tol=1e-3, P=6)
    assert used == [atoms.angles_for_single(came), 6]
    assert atoms.solve(GEO, 0.06, D2_IN, arriving_atoms=came, mesh=mesh, tol=1e-3)["gas"].P == 4
