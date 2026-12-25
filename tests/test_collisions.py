"""BGK solver along characteristics (collisions/moc.py): limits with a known answer."""
import shutil

import numpy as np
import pytest

from radiosity.geometry import box_geometry
from radiosity.moments import moments
from radiosity.solver import run_model
from radiosity.walls import wall_segments

if shutil.which("gcc") is None:
    pytest.skip("needs gcc", allow_module_level=True)
from collisions import dvm, fluid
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


@pytest.mark.parametrize("n", [5e19, 1e21])
def test_accelerated_gives_the_same_answer(n):
    g = {"gate1": {"n": n, "T": 300.0}, "gate2": {"n": n / 2, "T": 300.0}}
    a = dvm.solve(BOX, 0.05, g, D=16, tol=1e-7)
    b = dvm.solve(BOX, 0.05, g, D=16, tol=1e-7, accelerate=True)
    assert b["sweeps"] < a["sweeps"]
    assert b["balance"] == pytest.approx(1, abs=1e-6)
    for k in a["fractions"]:
        assert a["fractions"][k] == pytest.approx(b["fractions"][k], abs=1e-4)
    np.testing.assert_allclose(a["n"], b["n"], rtol=1e-3)


def test_fluid_model_equals_kinetic_solver_for_weak_flow_in_dense_gas():
    # the condition at the gates and the pump is derived for a small net flux
    g = {"gate1": {"n": 1e21, "T": 300.0}, "gate2": {"n": 0.9e21, "T": 300.0}}
    a = fluid.solve(BOX, 0.05, g, relax=0.5, zeta_pump=0.02)
    b = dvm.solve(BOX, 0.05, g, D=24, zeta_pump=0.02, accelerate=True)
    assert a["balance"] == pytest.approx(1, abs=1e-6)
    for k in a["fractions"]:
        assert a["fractions"][k] == pytest.approx(b["fractions"][k], abs=2e-3)
    np.testing.assert_allclose(a["n"], b["n"], rtol=0.02)


def test_no_false_convergence_in_very_dense_gas():
    """Cells of 140 mean free paths; the change per flight is far smaller than the error there."""
    g = {"gate1": {"n": 4e21, "T": 300.0}, "gate2": {"n": 3.6e21, "T": 300.0}}
    s = dvm.solve(BOX, 0.05, g, D=8, S=8, zeta_pump=0.02, accelerate=True)
    f = fluid.solve(BOX, 0.05, g, relax=0.5, zeta_pump=0.02)
    assert s["balance"] == pytest.approx(1, abs=1e-6)
    for k in f["fractions"]:
        assert s["fractions"][k] == pytest.approx(f["fractions"][k], abs=2e-3)


HOT = {"gate1": [{"n": 1e19, "T": 1500.0, "V": np.array([600.0, -900.0, 0.0])}], "gate2": [{"n": 2e19, "T": 600.0, "V": np.array([-300.0, 0.0, 0.0])}]}


def test_dg_hot_drifting_inflow_equals_view_factor_model():
    s = dvm.solve(BOX, 0.025, HOT, rate=0, D=96, S=16)
    m = run_model(0.025, 0.3, HOT, geometry=BOX)
    assert s["fractions"]["pumped"] == pytest.approx(m["pumped_fraction"], abs=2e-3)
    for g in HOT:
        assert s["fractions"][g] == pytest.approx(m["leaving_fraction"][g], abs=2e-3)


def test_dg_returning_molecules_add_up_to_the_gate_fraction():
    s = dvm.solve(BOX, 0.05, HOT, D=24, S=16, accelerate=True)
    assert s["balance"] == pytest.approx(1, abs=1e-3)
    for g in HOT:
        assert s["gates"][g]["flux"].sum() / s["inflow"] == pytest.approx(s["fractions"][g], rel=1e-6)
        assert (s["gates"][g]["flux"] > -1e-3 * s["gates"][g]["flux"].max()).all()


@pytest.mark.parametrize("prandtl", [1.0, 2 / 3])
def test_heat_conduction_in_dense_gas(prandtl):
    """q = -(5/2) (k/m) (mu / Pr) grad T away from the walls."""
    n = 1e21
    s = dvm.solve(BOX, 0.05, {g: {"n": n, "T": 330.0} for g in REST}, zeta_pump=0.0, D=16, accelerate=True, prandtl=prandtl)
    mesh = s["mesh"]
    X, m = mesh.xy[mesh.tri], s["x"][:18 * mesh.K].reshape(mesh.K, 3, 6)
    T = 300 * (1 + m[..., 3] / m[..., 0] - 2 / 3 * ((m[..., 1:3] / m[..., :1])**2).sum(2))
    grad = np.linalg.solve(X[:, 1:] - X[:, :1], (T[:, 1:] - T[:, :1])[..., None])[..., 0]
    inside = np.abs(X.mean(1) - 0.25).max(1) < 0.15
    bgk = (-2.5 * dvm.K_B / dvm.M_D2 * dvm.K_B * s["T"] / dvm.RATE_EIRENE)[inside, None] * grad[inside]
    assert (s["q"][inside] * bgk).sum() / (bgk**2).sum() == pytest.approx(1 / prandtl, rel=0.03)


@pytest.mark.parametrize("rate", [0, dvm.RATE_EIRENE])
def test_dg_equilibrium_with_hot_walls(rate):
    s = dvm.solve(BOX, 0.05, {g: {"n": 5e19, "T": 800.0} for g in REST}, rate=rate, zeta_pump=0.0, absorbance={g: 0.5 for g in REST}, D=16,
                  tol=1e-8, accelerate=rate > 0, T_wall=800.0)
    np.testing.assert_allclose(s["n"], 1e20, rtol=1e-5)         # half of what arrives goes out: twice the density of the inflow
    np.testing.assert_allclose(s["T"], 800.0, rtol=1e-5)


def test_dg_wall_temperatures_as_in_view_factor_model():
    gates = {g: [{**v, "V": np.zeros(3)}] for g, v in REST.items()}
    walls = {x: 400.0 + 200 * i for i, x in enumerate(wall_segments(dvm.build_mesh(BOX, 0.05)[0]))}
    kw = dict(absorbance={"gate1": 0.5}, T_wall=walls, T_reflect={"gate1": 500.0})
    s = dvm.solve(BOX, 0.025, gates, rate=0, D=96, S=16, **kw)
    m = run_model(0.025, 0.3, gates, geometry=BOX, **kw)
    assert s["fractions"]["pumped"] == pytest.approx(m["pumped_fraction"], abs=2e-3)
    mesh = s["mesh"]
    X = mesh.xy[mesh.tri].mean(1)
    inside = np.abs(X - 0.25).max(1) < 0.2
    f = moments(X[inside], m)
    np.testing.assert_allclose(s["n"][inside], f["n"], rtol=0.02)
    np.testing.assert_allclose(s["T"][inside], f["T"], rtol=0.02)


def test_accelerated_gives_the_same_answer_with_hot_walls():
    names = wall_segments(dvm.build_mesh(BOX, 0.05)[0])
    kw = dict(D=16, S=14, tol=1e-7, absorbance={g: 0.5 for g in REST}, T_wall={x: 300.0 + 250 * i for i, x in enumerate(names)})
    g = {"gate1": {"n": 1e20, "T": 300.0}, "gate2": {"n": 5e19, "T": 900.0}}
    a, b = dvm.solve(BOX, 0.05, g, **kw), dvm.solve(BOX, 0.05, g, accelerate=True, **kw)
    assert b["balance"] == pytest.approx(1, abs=1e-6)
    for k in a["fractions"]:
        assert a["fractions"][k] == pytest.approx(b["fractions"][k], abs=1e-4)
    np.testing.assert_allclose(a["T"], b["T"], rtol=1e-3)


def test_hot_dense_inflow_converges_from_a_cold_start():
    """Wandered off (fractions 1.9) when steps were judged by the residual instead of the estimated error."""
    g = {"gate1": {"n": 2e20, "T": 1500.0, "V": (600.0, -900.0, 0.0)}, "gate2": {"n": 2e20, "T": 1000.0, "V": (-300.0, 0.0, 0.0)}}
    s = dvm.solve(BOX, 0.05, g, D=12, S=12, absorbance={x: 0.5 for x in g}, T_reflect={x: 300.0 for x in g}, accelerate=True, tol=1e-5)
    assert s["history"][-1] < 1e-5 and s["sweeps"] < 600
    assert s["balance"] == pytest.approx(1, abs=1e-4)


@pytest.mark.parametrize("T", [8000, 30000])
def test_very_hot_inflow(T):
    """exp(c^2) of the hottest speed point no longer fits in a double from about 5000 K. Without collisions the fractions must stay those of the
    view factor model; with collisions the case met below a real plasma: cold gas with a hot part."""
    gas = {"gate1": {"n": 2e19, "T": float(T)}, "gate2": {"n": 1e19, "T": float(T)}}
    m = run_model(0.05, 0.3, {g: [{**v, "V": np.zeros(3)}] for g, v in gas.items()}, geometry=BOX)
    s = dvm.solve(BOX, 0.05, gas, rate=0, D=48, S=20)
    assert s["fractions"]["pumped"] == pytest.approx(m["pumped_fraction"], abs=2e-3)
    s = dvm.solve(BOX, 0.05, {g: [{"n": v["n"], "T": 400.0}, {"n": 0.02 * v["n"], "T": float(T)}] for g, v in gas.items()}, D=24, S=20, accelerate=True)
    assert np.isfinite(s["T"]).all() and (s["n"] > 0).all() and s["balance"] == pytest.approx(1, abs=1e-3)


@pytest.mark.parametrize("T_max", [1, 3, 9, 27, 100])
def test_speed_points_resolve_cold_and_hot_gas(T_max):
    c, q, ref = dvm.speeds(20, T_max)
    for T in np.geomspace(1, T_max, 9):
        f = np.exp((ref - 1 / T) * c**2) / T
        np.testing.assert_allclose([(q * f).sum(), (q * c * f).sum(), (q * c**2 * f).sum()], [0.5, np.sqrt(np.pi * T) / 4, 0.5 * T], rtol=1e-3)


def test_default_speeds_are_enough_for_hot_inflow():
    """2900 K into a room at 300 K: with 12 speeds the balance is off by 0.002 (found by the reviewer, 2026-12-25)."""
    gas = {"gate1": {"n": 2e19, "T": 2900.0}, "gate2": {"n": 2e19, "T": 2900.0}}
    a, b = (dvm.solve(box_geometry(), 0.05, gas, D=16, S=S, accelerate=True) for S in (None, 32))
    assert a["balance"] == pytest.approx(1, abs=2e-4) and a["fractions"]["pumped"] == pytest.approx(b["fractions"]["pumped"], abs=3e-4)


def test_positivity_limiter_keeps_averages():
    m = np.zeros((3, 3, 6)); m[..., 0] = 1.0
    m[1, :, 0] = [1.0, 0.3, -0.2]; m[2, 0, 1] = 2.0             # negative density; a corner with more flow energy than total energy
    out = dvm.limited(m)
    np.testing.assert_allclose(out.mean(1), m.mean(1), atol=1e-14)
    np.testing.assert_array_equal(out[0], m[0])
    T = 1 + out[..., 3] / out[..., 0] - 2 / 3 * ((out[..., 1:3] / out[..., :1])**2).sum(-1)
    assert (out[..., 0] > 0).all() and (T > 0).all()
