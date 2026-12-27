"""Gas that comes in through the gates molecule by molecule, with its own place, direction and speed (collisions/dvm.py, arriving)."""
import numpy as np
import pytest

from collisions import dvm, model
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


@pytest.mark.parametrize("groups", [{}, {"ratio": 2.0}])
def test_temperature_groups_refuse_it(groups):
    """They would leave it out without a word."""
    a = {"place": np.array([[0.1, 0.5]]), "velocity": np.array([[0.0, -500.0, 0.0]]), "strength": np.array([1e20])}
    with pytest.raises(ValueError, match="temperature groups"):
        model.solve(BOX, 0.1, {**REST, "gate2": {"n": 1e18, "T": 9000.0}}, collisions="real", D=8, arriving={"gate1": a}, **groups)
