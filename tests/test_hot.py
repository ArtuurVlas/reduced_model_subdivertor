"""collisions/hot.py: hot inflow as a gas of its own (pairwise BGK for mixtures)."""
import shutil

import numpy as np
import pytest

if shutil.which("gcc") is None:
    pytest.skip("needs gcc", allow_module_level=True)
from collisions import dvm, hot
from collisions.gas import rate_d2, viscosity_d2
from radiosity.constants import K_B
from radiosity.geometry import box_geometry

GEO, KW = box_geometry(), dict(D=16, T_reflect=None)
COLD = {"gate1": {"n": 2e19, "T": 300.0}, "gate2": {"n": 1e19, "T": 300.0}}
MIX = {"gate1": [{"n": 2e19, "T": 300.0}, {"n": 1e18, "T": 20000.0}], "gate2": {"n": 1e19, "T": 300.0}}


def values(s):
    return np.array([*s["fractions"].values()])


def test_without_hot_gas_it_is_dvm():
    a, b = hot.solve(GEO, 0.05, COLD, prandtl=2 / 3, **KW), dvm.solve(GEO, 0.05, COLD, rate=rate_d2, prandtl=2 / 3, accelerate=True, **KW)
    np.testing.assert_allclose(values(a), values(b), atol=1e-9)


def test_without_collisions_the_label_does_not_matter():
    a, b = hot.solve(GEO, 0.05, MIX, rate=0, pairs=False, **KW), dvm.solve(GEO, 0.05, MIX, rate=0, S=28, **KW)
    np.testing.assert_allclose(values(a), values(b), atol=5e-4)


def test_hot_gas_is_conserved_and_mesh_does_not_matter():
    a, b = (hot.solve(GEO, h, MIX, prandtl=2 / 3, **KW) for h in (0.05, 0.035))
    assert a["balance"] == pytest.approx(1, abs=5e-4) and a["hits"] == pytest.approx(a["entering"], rel=1e-3)
    np.testing.assert_allclose(values(a), values(b), atol=1e-3)


def test_energy_goes_from_the_hot_to_the_cold_gas():
    """Guards the temperature and velocity of the pair target: what the hot molecules lose in flight is what the cold gas gets."""
    lost, given = hot.solve(GEO, 0.05, MIX, prandtl=2 / 3, tol=1e-6, **KW)["energy"]
    assert lost > 0 and given == pytest.approx(lost, rel=2e-3)


def test_labels_on_one_gas_change_little():
    """Everything at 300 K but called hot: the pairs then stand for collisions in one gas, so nearly the BGK result."""
    a, b = hot.solve(GEO, 0.05, COLD, T_hot=200.0, rate=hot.self_rate, **KW), dvm.solve(GEO, 0.05, COLD, rate=hot.self_rate, accelerate=True, **KW)
    np.testing.assert_allclose(values(a), values(b), atol=0.01)


def test_known_limit_of_isotropic_scattering():
    """Phelps' momentum cross section with isotropic scattering gives D2 at 300 K a viscosity 28 % above the measured one: real scattering is not isotropic. So self_rate is only
    for collisions among hot molecules; the cold gas uses the measured viscosity (rate_d2). This test keeps that number in sight."""
    assert K_B * 300 / hot.self_rate(300.0) / viscosity_d2(300.0) == pytest.approx(1.28, abs=0.02)
