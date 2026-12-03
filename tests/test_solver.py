import numpy as np
import pytest

from constants import K_B, M_D2
from gatesource import default_gates
from mesh import build_box_panels
from solver import panel_zeta, run_model, solve_radiosity
from viewfactors import view_factor_matrix

DRIFT = {"gate1": [{"n": 1e19, "T": 300.0, "V": np.array([600.0, -600.0, 300.0])}],
         "gate2": [{"n": 1e19, "T": 300.0, "V": np.array([600.0, -600.0, 300.0])}]}


def _balance(r):
    return r["pumped"] + sum(r["leaving"].values())


def test_panel_zeta():
    p = build_box_panels(0.05)
    z = panel_zeta(p, 0.3)
    assert np.all(z[p["label"] == "wall"] == 0.0)
    assert np.all(z[p["label"] == "pump"] == 0.3)
    assert np.all(z[(p["label"] == "gate1") | (p["label"] == "gate2")] == 1.0)


@pytest.mark.parametrize("gates", [None, DRIFT], ids=["rest", "drift"])
def test_conservation(gates):
    r = run_model(mesh_size=0.02, zeta_pump=0.3, gates=gates)
    # the solver conserves exactly what the gates inject (sum Y) ...
    assert _balance(r) == pytest.approx(r["Y"].sum(), rel=1e-10)
    # ... which equals the analytic inflow up to the gate-source quadrature
    assert _balance(r) == pytest.approx(sum(r["inflow"].values()), rel=1e-6)
    assert r["pumped_fraction"] + sum(r["leaving_fraction"].values()) == pytest.approx(1.0, abs=1e-6)


def test_uniform_J_is_source_free_solution():
    p = build_box_panels(0.02)
    F = view_factor_matrix(p)
    N = p["length"]                      # uniform J = 1
    assert np.allclose(F.T @ N, N, rtol=1e-12, atol=0)


def test_equilibrium_no_pump():
    r = run_model(mesh_size=0.02, zeta_pump=0.0)
    vbar = np.sqrt(8 * K_B * 300.0 / (np.pi * M_D2))
    solid = np.isin(r["panels"]["label"], ["wall", "pump"])
    assert np.allclose(r["J"][solid], 1e19 * vbar / 4, rtol=1e-6, atol=0)
    assert r["pumped"] == 0.0
    assert sum(r["leaving"].values()) == pytest.approx(sum(r["inflow"].values()), rel=1e-6)


def test_perfect_pump():
    r = run_model(mesh_size=0.02, zeta_pump=1.0)
    assert np.all(np.isfinite(r["emitted"]))
    assert _balance(r) == pytest.approx(r["Y"].sum(), rel=1e-10)
    assert 0.0 < r["pumped_fraction"] < 1.0


def test_mesh_refinement():
    f = [run_model(mesh_size=h)["pumped_fraction"] for h in (0.04, 0.02, 0.01, 0.005)]
    assert abs(f[3] - f[2]) < abs(f[1] - f[0])


def test_solve_radiosity_small_system():
    # Two facing plates, one perfect absorber: N_0 = (1 - z_0)(F_10 N_1 + Y_0)
    F = np.array([[0.0, 0.4], [0.4, 0.0]])
    Y = np.array([1.0, 0.0])
    zeta = np.array([0.0, 1.0])
    N = solve_radiosity(F, Y, zeta)
    assert np.allclose(N, [1.0, 0.0])
