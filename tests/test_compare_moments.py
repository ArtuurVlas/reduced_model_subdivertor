import numpy as np
import pytest

from compare import compare_moments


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
    # per cell z = (det - MC) / sigma; pure noise gives rms ~1.06 (Student-t, 19 dof).
    # Cells not fully inside the gas are NaN in both and left out.
    ok = np.isfinite(det["n"])
    assert np.array_equal(ok, np.isfinite(mc["n"]))
    for key, a, b, e in (("n", det["n"], mc["n"], mc["n_err"]),
                         ("T", det["T"], mc["T"], mc["T_err"]),
                         ("u_x", det["u"][:, 0], mc["u"][:, 0], mc["u_err"][:, 0]),
                         ("u_y", det["u"][:, 1], mc["u"][:, 1], mc["u_err"][:, 1])):
        z = ((a - b) / e)[ok]
        assert np.sqrt(np.mean(z**2)) < 1.3, f"{key}: rms z = {np.sqrt(np.mean(z**2)):.2f}"
        assert np.all(np.abs(z) < 5), f"{key}: max |z| = {np.abs(z).max():.2f}"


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
