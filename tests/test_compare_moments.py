import numpy as np
import pytest

from compare import compare_moments, z_summary


def _gates(V):
    c = {"n": 1e19, "T": 300.0, "V": np.asarray(V, dtype=float)}
    return {"gate1": [c], "gate2": [dict(c)]}


@pytest.mark.slow
@pytest.mark.parametrize("V", [(0.0, 0.0, 0.0), (600.0, -600.0, 300.0)], ids=["rest", "drift"])
def test_cell_moments_match_tpmc(V):
    det, mc = compare_moments(0.01, 0.3, _gates(V), 200_000, 12345)
    _assert_agree(det, mc)


@pytest.mark.slow
def test_cell_moments_match_tpmc_mixed_walls():
    T_wall = {"pump": 77.0, "right": 600.0, "top": 300.0, "left": 450.0}
    det, mc = compare_moments(0.01, 0.3, _gates((0.0, 0.0, 0.0)), 200_000, 12345, T_wall=T_wall)
    _assert_agree(det, mc)


def _assert_agree(det, mc):
    # per cell z = (det - MC) / sigma, split into the shift common to all cells (one draw:
    # at most N(0, 1)) and the scatter around it (pure noise: ~1.06, Student-t, 19 dof);
    # see compare.z_summary. Cells not fully inside the gas are NaN in both and left out.
    ok = np.isfinite(det["n"])
    assert np.array_equal(ok, np.isfinite(mc["n"]))
    for key, a, b, e in (("n", det["n"], mc["n"], mc["n_err"]),
                         ("T", det["T"], mc["T"], mc["T_err"]),
                         ("u_x", det["u"][:, 0], mc["u"][:, 0], mc["u_err"][:, 0]),
                         ("u_y", det["u"][:, 1], mc["u"][:, 1], mc["u_err"][:, 1])):
        s = z_summary(((a - b) / e)[ok])
        assert abs(s["shift"]) < 3, f"{key}: shift {s['shift']:.2f}"
        assert s["scatter"] < 1.3, f"{key}: scatter {s['scatter']:.2f}"
        assert s["max_dev"] < 5, f"{key}: max |z - shift| {s['max_dev']:.2f}"


def test_compare_moments_same_grid():
    det, mc = compare_moments(0.05, 0.3, _gates((0, 0, 0)), 2_000, 1, nx=4, ny=5)
    assert det["n"].shape == mc["n"].shape == (20,)
    assert np.array_equal(det["x_edges"], mc["x_edges"])
    assert np.array_equal(det["y_edges"], mc["y_edges"])


# ---- arbitrary polygon geometry ---------------------------------------------------

from pathlib import Path

from radiosity.geometry import load_geometry

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.slow
@pytest.mark.parametrize("g, grid", [("step", 4), ("jt60sa", 30)])
def test_cell_moments_match_tpmc_polygon(g, grid):
    name = "step" if g == "step" else "jt60sa_subdivertor"
    det, mc = compare_moments(0.02, 0.3, _gates((600.0, -600.0, 300.0)), 200_000, 12345,
                              nx=grid, ny=grid, geometry=load_geometry(ROOT / f"geometries/{name}.toml"))
    assert np.isfinite(det["n"]).sum() >= (12 if g == "step" else 200)
    _assert_agree(det, mc)


# ---- common shift of the Monte Carlo cells ------------------------------------------


def test_z_summary_separates_common_shift():
    # every cell shares one draw (all cells are tallied from the same particles), plus
    # its own noise: rms z is about sqrt(1 + shift^2), the scatter around the shift about 1
    rng = np.random.default_rng(3)
    z = 1.0 + rng.standard_normal(5000)
    s = z_summary(z)
    assert np.sqrt(np.mean(z**2)) > 1.3
    assert s["shift"] == pytest.approx(1.0, abs=0.05)
    assert s["scatter"] == pytest.approx(1.0, abs=0.05)
    assert s["max_dev"] == pytest.approx(np.abs(z - z.mean()).max())
    assert z_summary(np.array([np.nan, 1.0, 3.0]))["shift"] == 2.0      # NaN cells left out


@pytest.mark.slow
def test_cell_moments_jt60sa_common_shift():
    # this seed shifts the whole MC density map by ~0.9 sigma: rms z 1.33, scatter 0.98
    from radiosity.geometry import load_geometry
    g = {"n": 1e19, "T": 812.0, "V": np.zeros(3)}
    det, mc = compare_moments(0.01, 0.3, {"gate1": [g], "gate2": [dict(g)]}, 200_000, 12345,
                              30, 30, T_wall=812.0,
                              geometry=load_geometry(ROOT / "geometries/jt60sa_subdivertor.toml"))
    _assert_agree(det, mc)


@pytest.mark.slow
def test_jt60sa_partly_absorbing_gate():
    # gate1 alpha = 0.5 (re-emits at 812 K), gate2 alpha = 1, as case_jt60sa.toml otherwise
    from compare import compare_case
    geo = load_geometry(ROOT / "geometries/jt60sa_subdivertor.toml")
    g = {"n": 1e19, "T": 812.0, "V": np.zeros(3)}
    gates, a = {"gate1": [g], "gate2": [dict(g)]}, {"gate1": 0.5}
    det, mc = compare_case(0.01, 0.3, gates, 200_000, 12345, T_wall=812.0, geometry=geo,
                           absorbance=a)
    assert abs(det["pumped_fraction"] - mc["pumped_fraction"]) < 4 * mc["pumped_fraction_err"]
    det, mc = compare_moments(0.01, 0.3, gates, 200_000, 12345, 10, 10, T_wall=812.0,
                              geometry=geo, absorbance=a)
    _assert_agree(det, mc)


def test_cell_moments_gate_reflecting_hot():
    # open gate2 re-emits at T_reflect = 1500 K, walls 300 K: the MC must use T_gate too
    gates = {"gate1": [{"n": 1e19, "T": 300.0, "V": np.zeros(3)}], "gate2": []}
    det, mc = compare_moments(0.05, 0.3, gates, 200_000, 12345, 6, 6, T_wall=300.0,
                              absorbance={"gate2": 0.2}, T_reflect={"gate2": 1500.0})
    assert np.nanmax(det["T"]) > 400.0          # a clear T gradient from the hot gate
    _assert_agree(det, mc)
