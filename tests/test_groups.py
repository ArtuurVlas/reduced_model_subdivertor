"""collisions/groups.py: temperature groups of one gas with collisions between every pair of groups."""
import shutil

import numpy as np
import pytest

if shutil.which("gcc") is None:
    pytest.skip("needs gcc", allow_module_level=True)
from collisions import dvm, groups
from collisions.gas import rate_d2
from radiosity.geometry import box_geometry

GEO, KW = box_geometry(), dict(D=16)
COLD = {"gate1": {"n": 2e19, "T": 300.0}, "gate2": {"n": 1e19, "T": 300.0}}
MIX = {"gate1": [{"n": 2e19, "T": 300.0}, {"n": 1e18, "T": 20000.0}], "gate2": {"n": 1e19, "T": 300.0}}


def values(s):
    return np.array([*s["fractions"].values()])


def test_collisions_keep_number_momentum_and_energy():
    r = np.random.default_rng(1)
    n, u, T = 1e19 * r.random((5, 7)), 2000 * r.normal(size=(5, 7, 2)), 300 * 2.0 ** (np.arange(5)[:, None] + 0.4 * r.random((5, 7)))
    loss, num, mom, en = groups.exchange(n, u, T, 2.0)
    e = 3 * groups.K_B * T / groups.M_D2 + (u**2).sum(2)
    np.testing.assert_allclose(num.sum(0), (loss * n).sum(0), rtol=1e-6)
    np.testing.assert_allclose(mom.sum(0), ((loss * n)[..., None] * u).sum(0), rtol=1e-6, atol=1e-6 * np.abs(mom).max())
    np.testing.assert_allclose(en.sum(0), (loss * n * e).sum(0), rtol=1e-6)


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
