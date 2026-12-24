"""BGK solver along characteristics (collisions/moc.py): limits with a known answer."""
import shutil

import numpy as np
import pytest

from radiosity.geometry import box_geometry
from radiosity.solver import run_model

if shutil.which("gcc") is None:
    pytest.skip("needs gcc", allow_module_level=True)
from collisions import dvm
from collisions.moc import solve, speed_quadrature

BOX = box_geometry()
REST = {"gate1": {"n": 2e19, "T": 300.0}, "gate2": {"n": 1e19, "T": 300.0}}


def test_speed_quadrature():
    c, q = speed_quadrature(12)
    np.testing.assert_allclose([q.sum(), (q * c).sum(), (q * c**2).sum()], [0.5, np.sqrt(np.pi) / 4, 0.5], rtol=1e-12)


def test_without_collisions_equals_view_factor_model():
    s = solve(BOX, 0.05, REST, rate=0, D=192)
    m = run_model(0.05, 0.3, {g: [{**v, "V": np.zeros(3)}] for g, v in REST.items()}, geometry=BOX)
    assert s["fractions"]["pumped"] == pytest.approx(m["pumped_fraction"], abs=1e-3)
    for g in REST:
        assert s["fractions"][g] == pytest.approx(m["leaving_fraction"][g], abs=1e-3)


@pytest.mark.parametrize("n", [1e18, 1e20])
def test_equilibrium_stays_uniform(n):
    s = solve(BOX, 0.05, {g: {"n": n, "T": 300.0} for g in REST}, zeta_pump=0.0, D=16, tol=1e-8)
    np.testing.assert_allclose(s["n"], n, rtol=1e-5)
    np.testing.assert_allclose(s["T"], 300.0, rtol=1e-5)
    assert np.abs(s["u"]).max() < 0.02


def test_particles_are_conserved_with_collisions():
    s = solve(BOX, 0.05, REST, D=16, tol=1e-7)
    assert s["balance"] == pytest.approx(1, abs=1e-5)
    assert (s["n"] > 0).all()


# second approach: discontinuous Galerkin (collisions/dvm.py)

def test_dg_without_collisions_equals_view_factor_model():
    s = dvm.solve(BOX, 0.05, REST, rate=0, D=96)
    m = run_model(0.05, 0.3, {g: [{**v, "V": np.zeros(3)}] for g, v in REST.items()}, geometry=BOX)
    assert s["fractions"]["pumped"] == pytest.approx(m["pumped_fraction"], abs=1e-3)
    for g in REST:
        assert s["fractions"][g] == pytest.approx(m["leaving_fraction"][g], abs=1e-3)


@pytest.mark.parametrize("n", [1e18, 1e20])
def test_dg_equilibrium_stays_uniform(n):
    s = dvm.solve(BOX, 0.05, {g: {"n": n, "T": 300.0} for g in REST}, zeta_pump=0.0, D=16, tol=1e-9)
    np.testing.assert_allclose(s["n"], n, rtol=1e-5)
    np.testing.assert_allclose(s["T"], 300.0, rtol=1e-5)
    assert np.abs(s["u"]).max() < 0.02


def test_both_solvers_agree_with_collisions():
    a, b = solve(BOX, 0.025, REST, D=96, tol=1e-5), dvm.solve(BOX, 0.025, REST, D=96)
    assert b["balance"] == pytest.approx(1, abs=1e-4)
    for k in a["fractions"]:
        assert a["fractions"][k] == pytest.approx(b["fractions"][k], abs=1e-3)
    assert np.average(a["n"], weights=a["tracks"].area) == pytest.approx(np.average(b["n"], weights=b["mesh"].area), rel=2e-3)
