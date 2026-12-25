"""Real D2 in the collision model: published viscosity, and a rate that follows the temperature."""
import shutil

import numpy as np
import pytest

from collisions.gas import rate_d2, viscosity_d2
from radiosity.geometry import box_geometry

if shutil.which("gcc") is None:
    pytest.skip("needs gcc", allow_module_level=True)
from collisions import dvm

BOX = box_geometry()
GAS = {"gate1": {"n": 2e20, "T": 300.0}, "gate2": {"n": 1e20, "T": 300.0}}


@pytest.mark.parametrize("T, eta", [(150, 7.847), (250, 11.16), (450, 16.67), (700, 22.61), (900, 26.95), (1300, 34.90), (2000, 47.32)])
def test_viscosity_between_the_table_points(T, eta):
    assert viscosity_d2(T) * 1e6 == pytest.approx(eta, rel=6e-3)


def test_rate_as_function_equals_the_same_constant():
    a = dvm.solve(BOX, 0.1, GAS, D=12, accelerate=True, rate=3e-16)["fractions"]
    b = dvm.solve(BOX, 0.1, GAS, D=12, accelerate=True, rate=lambda T: np.full_like(T, 3e-16))["fractions"]
    assert a == pytest.approx(b, abs=1e-6)


def test_isothermal_gas_only_sees_the_rate_at_its_temperature():
    """Equal gates and full balance: gas at rest at 600 K everywhere, whatever the rate does at other temperatures."""
    g = {k: {"n": 1e20, "T": 600.0} for k in GAS}
    s = dvm.solve(BOX, 0.1, g, D=12, zeta_pump=0, accelerate=True, T_wall=600.0, rate=rate_d2)
    np.testing.assert_allclose(s["T"], 600, rtol=1e-4)
    np.testing.assert_allclose(s["n"], 1e20, rtol=1e-4)


def test_hot_wall_gas_uses_the_local_rate():
    """Walls at 900 K, gas from the gates at 300 K: the answer lies between those with the rate of 300 K and of 900 K."""
    f = lambda rate: dvm.solve(BOX, 0.1, GAS, D=12, accelerate=True, T_wall=900.0, rate=rate)["fractions"]["pumped"]
    lo, mid, hi = f(float(rate_d2(300))), f(rate_d2), f(float(rate_d2(900)))
    assert min(lo, hi) < mid < max(lo, hi)
