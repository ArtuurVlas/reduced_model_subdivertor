"""Gas that comes in through the gates molecule by molecule, with its own place, direction and speed (collisions/dvm.py, arriving)."""
import numpy as np
import pytest

from collisions import dvm, groups, model
from collisions.gas import rate_d2
from radiosity.constants import K_B, M_D2
from radiosity.geometry import box_geometry
from radiosity.mesh import build_mesh

BOX = box_geometry()
REST = {"gate1": {"n": 1e19, "T": 300.0}, "gate2": {"n": 2e19, "T": 300.0}}


def molecules(x0, x1, N, T, V=(0.0, 0.0, 0.0), seed=1):
    """N molecules that cross a gate on the top wall downwards: a gas of density 1 at T that drifts with V; strength: per second and metre of depth."""
    rng, s = np.random.default_rng(seed), np.sqrt(K_B * T / M_D2)
    v = np.empty((0, 3))
    top = 6 * s + abs(V[1])
    while len(v) < N:
        w = rng.normal(size=(N, 3)) * s + V
        v = np.concatenate([v, w[(w[:, 1] < 0) & (rng.random(N) * top < -w[:, 1])]])
    a = V[1] / s / np.sqrt(2)
    from math import erf, exp, pi, sqrt
    flux = s * (exp(-a * a) / sqrt(2 * pi) - V[1] / s / 2 * (1 - erf(a)))
    return {"place": np.column_stack([rng.uniform(x0, x1, N), np.full(N, 0.5)]), "velocity": v[:N], "strength": np.full(N, flux * (x1 - x0) / N)}


def test_flux_momentum_and_energy_are_kept_exactly():
    panels, nodes, triangles, _ = build_mesh(BOX, 0.05)
    mesh = dvm.Mesh(nodes, triangles, panels, 16)
    T0, n0 = 300.0, 1e19
    v0 = np.sqrt(2 * K_B * T0 / M_D2)
    c, q, ref = dvm.speeds(16, 40.0)
    a = molecules(0.0, 0.15, 500, 2000.0, (900.0, -100.0, 300.0))
    a["velocity"][0] = [3000.0, -5.0, 0.0]        # nearly along the gate, both ways
    a["velocity"][1] = [-3000.0, -5.0, 0.0]
    a["strength"] = np.random.default_rng(3).random(500) * 1e20
    k = panels["label"] == "gate1"
    gin = dvm.incoming(mesh, {g: [v] for g, v in REST.items()}, c, ref, n0, T0, {"gate1": a}, q)[1]
    N = np.stack([panels["p1"][:, 1] - panels["p0"][:, 1], panels["p0"][:, 0] - panels["p1"][:, 0]], 1)
    into = np.clip(-(N @ np.stack([mesh.ex, mesh.ey])), 0, None)
    flux = (mesh.w * into[:, :, None, None] * gin * (q * c)[:, None])[k] * n0 * v0
    e = np.stack([mesh.ex, mesh.ey], 1)
    w, v = a["strength"], a["velocity"]
    assert flux[..., 0].sum() == pytest.approx(w.sum(), rel=1e-12)
    np.testing.assert_allclose(np.einsum("bds,di,s->i", flux[..., 0], e, c) * v0, w @ v[:, :2], rtol=1e-11)
    energy = np.einsum("bds,s->", flux[..., 0], c**2) + flux[..., 1].sum()
    assert energy * v0**2 == pytest.approx(w @ (v**2).sum(1), rel=1e-12)
    # and every molecule at its own panel
    x = (panels["p0"] + panels["p1"])[k, 0] / 2
    half = np.abs(panels["p1"] - panels["p0"])[k, 0] / 2
    for i, (m, h) in enumerate(zip(x, half)):
        assert flux[i, ..., 0].sum() == pytest.approx(w[np.abs(a["place"][:, 0] - m) < h].sum(), rel=1e-12)


@pytest.mark.parametrize("rate", [0, None])
def test_molecules_of_a_maxwellian_give_the_answer_of_the_maxwellian(rate):
    V = (400.0, -300.0, 0.0)
    gates = {"gate1": {"n": 2e19, "T": 300.0}, "gate2": {"n": 1e19, "T": 900.0, "V": V}}
    a = molecules(0.35, 0.5, 200000, 900.0, V)
    a["strength"] = a["strength"] * 1e19
    kw = dict(zeta_pump=0.3, D=24, S=16, **({} if rate is None else {"rate": rate}))
    one, two = dvm.solve(BOX, 0.05, gates, **kw), dvm.solve(BOX, 0.05, gates, arriving={"gate2": a}, **kw)
    assert two["balance"] == pytest.approx(1, abs=1e-4)
    assert two["inflow"] == pytest.approx(one["inflow"], rel=2e-3)
    for k in one["fractions"]:
        assert two["fractions"][k] == pytest.approx(one["fractions"][k], abs=1.5e-3)
    A = one["mesh"].area
    for k, tol in (("n", 0.01), ("T", 0.01)):
        assert np.average(two[k], weights=A) == pytest.approx(np.average(one[k], weights=A), rel=tol)


def test_beam_lands_where_it_is_aimed():
    """A thin beam onto the right wall does the same as gas set free there; onto the pump, all is pumped."""
    def beam(target):
        d = np.array([*target, 0.0]) - [0.1, 0.5, 0.0]
        return {"place": np.array([[0.1, 0.5]]), "velocity": (d / np.linalg.norm(d) * 1500.0)[None], "strength": np.array([1e21])}
    kw = dict(rate=0, zeta_pump=1.0, D=96)
    tiny = {"gate1": {"n": 1e19, "T": 300.0}, "gate2": {"n": 1e10, "T": 300.0}}
    s = dvm.solve(BOX, 0.025, tiny, arriving={"gate1": beam((0.3, 0.0))}, **kw)
    assert s["fractions"]["pumped"] == pytest.approx(1, abs=2e-3)
    s = dvm.solve(BOX, 0.025, tiny, arriving={"gate1": beam((0.5, 0.3))}, **kw)

    def free(P):
        k = (P["p0"][:, 0] == 0.5) & (P["p1"][:, 0] == 0.5) & (np.abs((P["p0"] + P["p1"])[:, 1] / 2 - 0.3) < 0.03)
        return np.where(k, 1e21 / P["length"][k].sum(), 0.0)
    r = dvm.solve(BOX, 0.025, {g: {"n": 1e10, "T": 300.0} for g in REST}, released=free, **kw)
    for k in s["fractions"]:
        assert s["fractions"][k] == pytest.approx(r["fractions"][k], abs=0.01)


def test_refuses_what_cannot_be_right():
    a = {"place": np.array([[0.1, 0.5]]), "velocity": np.array([[0.0, 500.0, 0.0]]), "strength": np.array([1e20])}
    with pytest.raises(ValueError, match="does not come in"):
        dvm.solve(BOX, 0.05, REST, rate=0, arriving={"gate1": a})
    a["velocity"] = np.array([[0.0, -1e6, 0.0]])
    with pytest.raises(ValueError, match="T_max"):
        dvm.solve(BOX, 0.05, REST, rate=0, arriving={"gate1": a})


# The standard model: temperature groups (collisions/groups.py, divide)
COLD_AND_HOT = {"gate1": [{"n": 1e19, "T": 300.0}, {"n": 5e17, "T": 6000.0}], "gate2": {"n": 5e18, "T": 300.0}}


def mixed(N, seed=1, V=(0.0, 0.0, 0.0)):
    """The gas of gate 1 in COLD_AND_HOT, N molecules of each part; V: drift of the hot part."""
    a, b = (molecules(0.0, 0.15, N, x["T"], v, seed + i) for i, (x, v) in enumerate(zip(COLD_AND_HOT["gate1"], ((0.0, 0.0, 0.0), V))))
    return {k: np.concatenate([a[k] * 1e19, b[k] * 5e17]) if k == "strength" else np.concatenate([a[k], b[k]]) for k in a}


def test_groups_divide_molecules_as_maxwellians():
    """Every molecule is shared out completely; the parts of the inflow and the temperatures of the gas are found back; gas at the temperature of the walls stays in group 0, its fast molecules too."""
    a = mixed(20000)
    E, w = groups.energies(a)
    part, share, T = groups.divide(E, w, groups.limits_of(4.0, 5), 300.0)               # limits 600, 2400, 9600 K ...
    assert part.min() >= 0
    np.testing.assert_allclose(part.sum(1), 1, rtol=1e-12)
    np.testing.assert_allclose(w @ part / w.sum(), share, atol=1e-5)
    hot = 0.05 * 20**0.5 / (1 + 0.05 * 20**0.5)
    np.testing.assert_allclose(share, [1 - hot, 0, hot, 0, 0], atol=0.01)
    assert T[0] == pytest.approx(300, rel=0.03) and T[2] == pytest.approx(6000, rel=0.03)
    assert w @ part @ (2 * T) == pytest.approx(w @ E, rel=2e-3)
    cold = groups.energies(molecules(0.0, 0.15, 20000, 300.0))
    assert groups.divide(*cold, groups.limits_of(2.0, 5), 300.0)[1][0] > 0.98
    assert (cold[0] / 2 > 2**0.5 * 300).mean() > 0.2                                    # by their energy alone these would be hot


def test_hottest_gas():
    """Never more than there is, and no hot gas in cold gas."""
    for seed in range(5):
        assert 290 < groups.hottest(molecules(0.0, 0.15, 5000, 300.0, seed=seed)) < 330
    assert 2000 < groups.hottest(mixed(5000)) < 6000
    assert groups.hottest(molecules(0.0, 0.15, 5000, 3000.0)) == pytest.approx(3000, rel=0.05)


def test_groups_keep_flux_momentum_and_energy_exactly(monkeypatch):
    """What the groups let in, summed, is what the molecules bring: caught on its way to the solvers."""
    a = mixed(2000, V=(2500.0, -500.0, 300.0))
    a["velocity"][0] = [20000.0, -3000.0, 0.0]                                          # one far faster than all others
    real, seen, total = dvm.incoming, [], np.zeros(4)
    def incoming(mesh, gas, c, ref, n0, T0, arriving=None, q=None):
        out = real(mesh, gas, c, ref, n0, T0, arriving, q)
        seen.append((mesh, c, q, n0, np.sqrt(2 * K_B * T0 / M_D2), out[1]))
        return out
    class Enough(Exception):
        pass
    def solve(geometry, mesh_size, gas, *, arriving, mesh, T_max, **kw):
        c, q, ref = dvm.speeds(8, T_max / 300.0)
        incoming(mesh, gas, c, ref, 1e19, 300.0, arriving, q)
        raise Enough
    monkeypatch.setattr(dvm, "incoming", incoming)
    monkeypatch.setattr(dvm, "solve", solve)
    with pytest.raises(Enough):
        groups.solve(BOX, 0.05, COLD_AND_HOT, D=16, arriving={"gate1": a})
    assert len(seen) > 4
    for mesh, c, q, n0, v0, gin in seen:
        P = mesh.panels
        k = P["label"] == "gate1"
        N = np.stack([P["p1"][:, 1] - P["p0"][:, 1], P["p0"][:, 0] - P["p1"][:, 0]], 1)
        flux = (mesh.w * np.clip(-(N @ np.stack([mesh.ex, mesh.ey])), 0, None)[:, :, None, None] * gin * (q * c)[:, None])[k].sum(0) * n0 * v0
        total += [flux[..., 0].sum(), *(np.einsum("ds,di,s->i", flux[..., 0], np.stack([mesh.ex, mesh.ey], 1), c) * v0), (flux[..., 0].sum(0) @ c**2 + flux[..., 1].sum()) * v0**2]
    w, v = a["strength"], a["velocity"]
    np.testing.assert_allclose(total, [w.sum(), w @ v[:, 0], w @ v[:, 1], w @ (v**2).sum(1)], rtol=1e-11)


@pytest.mark.parametrize("dense", [0.3, 1.0, 3.0])
def test_groups_give_the_answer_of_the_maxwellians(dense):
    """Free path over room size from 2 to 0.2. The limits are 3 to 4 times the noise of one sample."""
    gas = {g: [{**x, "n": x["n"] * dense} for x in (v if isinstance(v, list) else [v])] for g, v in COLD_AND_HOT.items()}
    a = mixed(50000)
    a["strength"] = a["strength"] * dense
    one, two = (groups.solve(BOX, 0.05, gas, D=24, **k) for k in ({}, dict(arriving={"gate1": a})))
    assert two["balance"] == pytest.approx(1, abs=2e-4) and np.nanmax(np.abs(two["group_balance"])) < 1e-3
    assert two["energy"][1] == pytest.approx(two["energy"][0], rel=5e-3)
    assert two["inflow"] == pytest.approx(one["inflow"], rel=2e-3)
    for k in one["fractions"]:
        assert two["fractions"][k] == pytest.approx(one["fractions"][k], abs=1.5e-3)
    for k in ("n", "T"):
        assert np.average(two[k], weights=one["mesh"].area) == pytest.approx(np.average(one[k], weights=one["mesh"].area), rel=0.006)
    for g in one["gates"]:                                                              # and what goes up, with its energy
        number, energy = (s["gates"][g]["flux"].sum() for s in (one, two)), ((s["gates"][g]["flux"] * s["gates"][g]["energy"]).sum() for s in (one, two))
        assert np.divide(*number) == pytest.approx(1, abs=5e-3) and np.divide(*energy) == pytest.approx(1, abs=1.2e-2)
        assert two["hot_up"][g][0] > 0


def test_groups_with_cold_molecules_are_dvm():
    a = molecules(0.0, 0.15, 20000, 300.0)
    a["strength"] = a["strength"] * 2e19
    kw = dict(D=16, S=16, tol=1e-5, arriving={"gate1": a})
    one, two = groups.solve(BOX, 0.05, REST, **kw), dvm.solve(BOX, 0.05, REST, rate=rate_d2, prandtl=2 / 3, es=True, accelerate=True, **kw)
    assert len(one["groups"]) == 1
    np.testing.assert_allclose([*one["fractions"].values()], [*two["fractions"].values()], atol=1e-9)
    few = groups.solve(BOX, 0.05, REST, **{**kw, "S": None})                            # 8 speeds, chosen by itself, high enough for the fastest molecule
    np.testing.assert_allclose([*few["fractions"].values()], [*one["fractions"].values()], atol=2e-4)


def test_hot_molecules_are_seen_although_the_maxwellians_say_cold():
    a = mixed(20000)
    one, two = (groups.solve(BOX, 0.05, {**COLD_AND_HOT, "gate1": g}, D=16, arriving={"gate1": a}) for g in (COLD_AND_HOT["gate1"], {"n": 1e19, "T": 300.0}))
    assert len(two["groups"]) > 1
    np.testing.assert_allclose([*two["fractions"].values()], [*one["fractions"].values()], atol=1e-3)


def test_standard_model_chooses_groups_and_starts_again():
    """Trials on the rough mesh, then a start from the earlier result with another sample: same groups, few rounds; twice as many molecules per second: chosen again."""
    one = model.solve(BOX, 0.05, COLD_AND_HOT, D=16, arriving={"gate1": mixed(20000)})
    assert len(one["groups"]) > 1 and one["group_error"] < 0.02
    two = model.solve(BOX, 0.05, COLD_AND_HOT, D=16, arriving={"gate1": mixed(20000, seed=7)}, start=one)
    assert two["chosen"] is one["chosen"] and two["rounds"] <= 6
    np.testing.assert_allclose([*two["fractions"].values()], [*one["fractions"].values()], atol=4e-3)
    more = mixed(20000)
    more["strength"] = more["strength"] * 2
    assert model.solve(BOX, 0.05, COLD_AND_HOT, D=16, arriving={"gate1": more}, start=one)["chosen"] is not one["chosen"]
