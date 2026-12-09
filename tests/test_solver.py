import numpy as np
import pytest

from radiosity.constants import K_B, M_D2
from radiosity.gatesource import default_gates
from radiosity.mesh import build_box_panels
from radiosity.solver import panel_zeta, run_model, solve_radiosity
from radiosity.viewfactors import view_factor_matrix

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
    # exact conservation: gate inflow = pumped + leaving through the gates
    assert _balance(r) == pytest.approx(sum(r["inflow"].values()), rel=1e-12)
    assert r["Y"].sum() == pytest.approx(sum(r["inflow"].values()), rel=1e-12)
    assert r["pumped_fraction"] + sum(r["leaving_fraction"].values()) == pytest.approx(1.0, abs=1e-12)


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
    assert sum(r["leaving"].values()) == pytest.approx(sum(r["inflow"].values()), rel=1e-12)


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


# ---- final review fixes ------------------------------------------------------------

def test_missing_gate_is_open_without_inflow():
    one = {"gate1": DRIFT["gate1"]}
    zero = {"gate1": DRIFT["gate1"], "gate2": [dict(DRIFT["gate1"][0], n=0.0)]}
    r1, r0 = run_model(0.02, 0.3, one), run_model(0.02, 0.3, zero)
    assert set(r1["leaving"]) == {"gate1", "gate2"}
    assert r1["inflow"]["gate2"] == 0.0
    assert r1["pumped_fraction"] + sum(r1["leaving_fraction"].values()) == pytest.approx(1.0, abs=1e-12)
    assert r1["pumped_fraction"] == pytest.approx(r0["pumped_fraction"], rel=1e-12)


def test_unknown_gate_label_raises():
    with pytest.raises(ValueError, match="gate3"):
        run_model(0.05, 0.3, {"gate1": DRIFT["gate1"], "gate3": DRIFT["gate1"]})


def test_run_model_returns_gates_and_mesh_size():
    r = run_model(0.05, 0.3, {"gate1": DRIFT["gate1"]})
    assert set(r["gates"]) == {"gate1", "gate2"}
    assert r["gates"]["gate2"] == []
    assert r["mesh_size"] == 0.05


WALLS = ("pump", "right", "top", "left")
MIXED = {"pump": 77.0, "right": 450.0, "top": 300.0, "left": 300.0}


def test_run_model_stores_T_wall():
    assert run_model(0.05)["T_wall"] == {s: 300.0 for s in WALLS}
    r = run_model(0.05, 0.3, T_wall=450.0)
    assert r["T_wall"] == {s: 450.0 for s in WALLS}
    assert r["T_panel"].shape == r["J"].shape


@pytest.mark.parametrize("T", [0.0, -1.0, float("nan"), float("inf")])
def test_run_model_rejects_bad_T_wall(T):
    with pytest.raises(ValueError, match="T_wall"):
        run_model(0.05, 0.3, T_wall=T)


@pytest.mark.parametrize("T_wall", [600.0, MIXED], ids=["600K", "mixed"])
def test_T_wall_leaves_fluxes_unchanged(T_wall):
    a, b = run_model(0.05, 0.3, DRIFT, T_wall=300.0), run_model(0.05, 0.3, DRIFT, T_wall=T_wall)
    for key in ("J", "Phi", "Y", "emitted", "arriving"):
        assert np.array_equal(a[key], b[key])
    for key in ("pumped", "pumped_fraction", "leaving", "leaving_fraction"):
        assert a[key] == b[key]


# ---- polygons --------------------------------------------------------------------

from pathlib import Path

from radiosity.geometry import box_geometry, load_geometry

ROOT = Path(__file__).resolve().parent.parent
SHAPES = {"step": "step", "jt60sa": "jt60sa_subdivertor"}
DRIFT1 = {"gate1": [{"n": 1e19, "T": 500.0, "V": np.array([600.0, -600.0, 300.0])}],
          "gate2": [{"n": 2e19, "T": 300.0, "V": np.zeros(3)}]}


@pytest.mark.parametrize("shape", list(SHAPES))
@pytest.mark.parametrize("gates", [None, DRIFT1], ids=["rest", "drift"])
def test_conservation_on_polygons(shape, gates):
    r = run_model(0.02, 0.3, gates, geometry=load_geometry(ROOT / f"geometries/{SHAPES[shape]}.toml"))
    assert _balance(r) == pytest.approx(sum(r["inflow"].values()), rel=1e-12)
    assert 0 < r["pumped_fraction"] < 1


def test_run_model_keeps_geometry():
    g = load_geometry(ROOT / "geometries/step.toml")
    assert run_model(0.05, geometry=g)["geometry"] is g
    assert run_model(0.05)["geometry"]["title"] == "box"


# Gate absorbance alpha: gates capture alpha, re-emit the rest diffusely at T_gate

def test_absorbance_one_is_unchanged():
    a = run_model(0.05)
    b = run_model(0.05, absorbance={"gate1": 1.0, "gate2": 1})
    for k in ("Y", "emitted", "arriving", "J", "Phi"):
        assert np.array_equal(a[k], b[k])
    assert a["pumped"] == b["pumped"] and a["leaving"] == b["leaving"]
    assert b["absorbance"] == {"gate1": 1.0, "gate2": 1.0}
    assert all(np.isnan(t) for t in b["T_gate"].values())


def test_reflecting_gates_everything_pumped():
    r = run_model(0.05, 0.3, absorbance={"gate1": 0.0, "gate2": 0.0})
    assert r["pumped_fraction"] == pytest.approx(1.0, abs=1e-10)
    assert all(abs(v) < 1e-10 for v in r["leaving_fraction"].values())


@pytest.mark.parametrize("absorbance", [{"gate1": 0.5}, {"gate1": 0.5, "gate2": 0.2}])
def test_conservation_with_absorbance(absorbance):
    r = run_model(0.05, 0.3, absorbance=absorbance)
    assert _balance(r) == pytest.approx(sum(r["inflow"].values()), rel=1e-12)


def test_open_gate_reflects_at_T_reflect():
    g = {"gate1": [{"n": 1e19, "T": 300.0, "V": np.zeros(3)}], "gate2": []}
    r = run_model(0.05, 0.3, g, absorbance={"gate2": 0.4}, T_reflect={"gate2": 500.0})
    assert _balance(r) == pytest.approx(sum(r["inflow"].values()), rel=1e-12)
    assert r["T_gate"]["gate2"] == 500.0
    gate2 = r["panels"]["label"] == "gate2"
    assert np.all(r["T_panel"][gate2] == 500.0)
    assert r["emitted"][gate2].sum() > 0


def test_no_sink_raises():
    with pytest.raises(ValueError, match="no sink"):
        run_model(0.05, 0.0, absorbance={"gate1": 0.0, "gate2": 0.0})


@pytest.mark.parametrize("bad", [{"gate1": -0.1}, {"gate1": 1.5}, {"gate1": float("nan")},
                                 {"gate3": 0.5}])
def test_bad_absorbance_raises(bad):
    with pytest.raises(ValueError):
        run_model(0.05, absorbance=bad)
