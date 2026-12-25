"""collisions/groups.py: temperature groups of one gas with collisions between every pair of groups."""
import shutil

import numpy as np
import pytest

if shutil.which("gcc") is None:
    pytest.skip("needs gcc", allow_module_level=True)
from collisions import dvm, groups
from collisions.gas import pair_rate, rate_d2, self_rate, speed_rate
from radiosity.constants import K_B, M_D2
from radiosity.geometry import box_geometry

GEO, KW = box_geometry(), dict(D=16)
COLD = {"gate1": {"n": 2e19, "T": 300.0}, "gate2": {"n": 1e19, "T": 300.0}}
MIX = {"gate1": [{"n": 2e19, "T": 300.0}, {"n": 1e18, "T": 20000.0}], "gate2": {"n": 1e19, "T": 300.0}}


def values(s):
    return np.array([*s["fractions"].values()])


def test_collisions_keep_number_momentum_and_energy():
    r = np.random.default_rng(1)
    n, u, T = 1e19 * r.random((5, 7)), 2000 * r.normal(size=(5, 7, 2)), 300 * 2.0 ** (np.arange(5)[:, None] + 0.4 * r.random((5, 7)))
    dev = 1e5 * r.normal(size=(5, 7, 3))
    loss, num, mom, sec, _ = groups.exchange(n, u, T, 2.0, dev, 1e9 * r.normal(size=(5, 7, 2)))
    e = 3 * groups.K_B * T / groups.M_D2 + (u**2).sum(2)
    np.testing.assert_allclose(num.sum(0), (loss * n).sum(0), rtol=1e-6)
    np.testing.assert_allclose(mom.sum(0), ((loss * n)[..., None] * u).sum(0), rtol=1e-6, atol=1e-6 * np.abs(mom).max())
    np.testing.assert_allclose(sec[..., [0, 2, 3]].sum((0, 2)), (loss * n * e).sum(0), rtol=1e-6)


def test_products_of_a_collision_against_sampled_collisions():
    """One hot, drifting, anisotropic group and a cold one: momentum, velocity variance and energy flux of the products as from isotropic scattering of sampled molecules."""
    r, N, k = np.random.default_rng(2), 2_000_000, groups.K_B / groups.M_D2
    T, u, dev = np.array([300.0, 2400.0]), np.array([[200.0, 0.0], [2500.0, 800.0]]), np.array([[0.0, 0, 0], [1.2e6, 5e5, -8e5]])
    cov = [np.array([[k * t + d[0], d[1], 0], [d[1], k * t + d[2], 0], [0, 0, k * t - d[0] - d[2]]]) for t, d in zip(T, dev)]
    a, b = (r.multivariate_normal([*v, 0], c, N) for v, c in zip(u, cov))
    part = r.random(N) < 0.2                    # hot group with a heat flux: a fifth of it moves faster along x
    b[:, 0] += 3000 * (part - 0.2)
    C = b - b.mean(0)
    T[1], heat = (C**2).mean() / k, np.array([[0.0, 0], (C[:, :2] * (C**2).sum(1)[:, None]).mean(0)])
    dev[1] = (C[:, 0]**2).mean() - k * T[1], (C[:, 0] * C[:, 1]).mean(), (C[:, 1]**2).mean() - k * T[1]
    e = r.normal(size=(N, 3))
    e *= (np.linalg.norm(a - b, axis=1) / np.linalg.norm(e, axis=1))[:, None]
    out = np.concatenate([(a + b + e) / 2, (a + b - e) / 2])
    n = np.array([[1e16], [1e16]])
    _, num, mom, sec, third = groups.exchange(n, u[:, None], T[:, None], 2.0, dev[:, None], heat[:, None])
    r1 = groups.self_rate(T[1:]) * 1e32         # without the collisions inside the hot group
    num[1] -= r1
    mom[1] -= r1 * u[1]
    third[1] -= r1 * (u[1] * ((u[1]**2).sum() + 5 * k * T[1]) + heat[1] / 3)
    sec[1] -= r1 * np.array([u[1, 0]**2 + k * T[1], u[1, 0] * u[1, 1], u[1, 1]**2 + k * T[1], k * T[1]])
    np.testing.assert_allclose(mom.sum(0)[0] / num.sum(), out.mean(0)[:2], rtol=3e-3)
    np.testing.assert_allclose(sec.sum(0)[0] / num.sum(), [(out[:, 0]**2).mean(), (out[:, 0] * out[:, 1]).mean(), (out[:, 1]**2).mean(), (out[:, 2]**2).mean()], rtol=1e-2)
    np.testing.assert_allclose(third.sum(0)[0] / num.sum(), (out[:, :2] * (out**2).sum(1)[:, None]).mean(0), rtol=6e-3)


def test_without_hot_gas_it_is_dvm():
    a, b = groups.solve(GEO, 0.05, COLD, **KW), dvm.solve(GEO, 0.05, COLD, rate=rate_d2, prandtl=2 / 3, es=True, accelerate=True, tol=1e-5, **KW)
    np.testing.assert_allclose(values(a), values(b), atol=1e-9)


def test_thin_gas_is_the_solution_without_collisions():
    thin = {"gate1": [{"n": 2e14, "T": 300.0}, {"n": 1e13, "T": 20000.0}], "gate2": {"n": 1e14, "T": 300.0}}
    a, b = groups.solve(GEO, 0.05, thin, **KW), dvm.solve(GEO, 0.05, thin, rate=0, S=28, **KW)
    np.testing.assert_allclose(values(a), values(b), atol=5e-4)


@pytest.fixture(scope="module")
def mix():
    return groups.solve(GEO, 0.05, MIX, tol=1e-6, **KW)


def test_particles_and_energy_are_conserved(mix):
    lost, given = mix["energy"]        # negative: a hot molecule that hits a cold one makes two fast ones, the hot groups take that energy along
    assert mix["balance"] == pytest.approx(1, abs=2e-4)
    assert abs(lost) > 0.1 and given == pytest.approx(lost, rel=1e-3)


def test_mesh_and_group_width_do_not_matter(mix):
    finer, narrow = groups.solve(GEO, 0.035, MIX, **KW), groups.solve(GEO, 0.05, MIX, ratio=2**0.5, **KW)
    np.testing.assert_allclose(values(finer), values(mix), atol=1e-3)
    np.testing.assert_allclose(values(narrow), values(mix), atol=2e-3)


def test_all_inflow_hot():
    """Nothing comes in cold: group 0 only holds what the walls send back."""
    s = groups.solve(GEO, 0.05, {"gate1": {"n": 2e19, "T": 1500.0, "V": (-500.0, -500.0, 0.0)}, "gate2": {"n": 1e19, "T": 1000.0}}, **KW)
    assert s["balance"] == pytest.approx(1, abs=2e-4) and s["energy"][1] == pytest.approx(s["energy"][0], rel=1e-3)
    assert s["cold"]["n"].min() > 0 and 300 < s["T"].mean() < 1500


def test_pair_rate_against_sampled_pairs():
    """Mean of g Q(g), weight g^2, over random pairs; and two halves of one gas collide about as often as the viscosity of that gas says."""
    rng = np.random.default_rng(3)
    for a, b, slip in ((300.0, 300.0, 0.0), (300.0, 2400.0, 3000.0), (300.0, 20000.0, 1000.0)):
        g = rng.normal(size=(1000000, 3)) * np.sqrt(K_B * (a + b) / M_D2) + [slip, 0, 0]
        g2 = (g**2).sum(1)
        assert float(pair_rate(np.array(a + b), np.array(slip**2))) == pytest.approx((g2 * speed_rate(np.sqrt(g2))).mean() / g2.mean(), rel=3e-3)
    for T in (300.0, 3000.0):
        assert 0.8 < float(pair_rate(np.array(2 * T), np.array(0.0))) / (2 * self_rate(T)) < 1


def test_dense_gas_with_only_hot_inflow_settles():
    """Extrapolating between the rounds from the start on made this fail."""
    s = groups.solve(GEO, 0.05, {"gate1": {"n": 2e20, "T": 1500.0, "V": (-500.0, -500.0, 0.0)}, "gate2": {"n": 2e20, "T": 1000.0}}, **KW)
    assert s["balance"] == pytest.approx(1, abs=1e-3)
