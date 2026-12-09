import numpy as np
import pytest

from radiosity.mesh import build_box_panels, panels_from_segments
from radiosity.viewfactors import view_factor_matrix


@pytest.fixture(scope="module")
def box():
    p = build_box_panels(0.02)
    return p, view_factor_matrix(p)


def test_perpendicular_plates():
    # Two plates sharing the edge at the origin, ccw around the quadrant x, y > 0
    w, h = 0.3, 0.2
    p = panels_from_segments([[0, 0], [0, h]], [[w, 0], [0, 0]], ["wall", "wall"])
    F = view_factor_matrix(p)
    expected = (1 + h / w - np.sqrt(1 + (h / w) ** 2)) / 2
    assert F[0, 1] == pytest.approx(expected, rel=1e-12)


def test_parallel_plates():
    # Two opposite plates of width w, distance h apart, both ccw
    w, h = 0.5, 0.2
    p = panels_from_segments([[0, 0], [w, h]], [[w, 0], [0, h]], ["wall", "wall"])
    F = view_factor_matrix(p)
    expected = np.sqrt(1 + (h / w) ** 2) - h / w
    assert F[0, 1] == pytest.approx(expected, rel=1e-12)


def test_box_reciprocity(box):
    p, F = box
    LF = p["length"][:, None] * F
    assert np.allclose(LF, LF.T, rtol=0, atol=1e-14)


def test_box_closure(box):
    _, F = box
    assert np.allclose(F.sum(axis=1), 1.0, rtol=0, atol=1e-12)


def test_collinear_zero(box):
    p, F = box
    top = np.where((p["p0"][:, 1] > 0.5 - 1e-12) & (p["p1"][:, 1] > 0.5 - 1e-12))[0]
    assert set(p["label"][top]) == {"gate1", "wall", "gate2"}
    assert np.all(F[np.ix_(top, top)] == 0.0)
    assert np.all(np.diag(F) == 0.0)
    assert np.all(F >= 0.0)


# ---- polygons: taut strings ----------------------------------------------------

from pathlib import Path

from radiosity.geometry import load_geometry
from radiosity.mesh import build_panels
from radiosity.visibility import taut_distances, visible_pieces

ROOT = Path(__file__).resolve().parent.parent
STEP_G = load_geometry(ROOT / "geometries/step.toml")
JT_G = load_geometry(ROOT / "geometries/jt60sa_subdivertor.toml")


def _block(p, F, a, b):
    """L_a F(a -> b) summed over the panels of segments a and b, divided by L_a."""
    i, j = p["segment"] == a, p["segment"] == b
    return (p["length"][i, None] * F[np.ix_(i, j)]).sum() / p["length"][i].sum()


def quadrature_F(panels, n_gauss):
    """Approach B: Gauss-Legendre along panel i of |sin a_2 - sin a_1| / 2 over the
    visible pieces of every panel j (derivation.md, polygon part 3, step A)."""
    N = len(panels["length"])
    F = np.zeros((N, N))
    xq, wq = np.polynomial.legendre.leggauss(n_gauss)
    for i in range(N):
        a, b, t = panels["p0"][i], panels["p1"][i], panels["tangent"][i]
        s = 0.5 * (a + b) + 0.5 * xq[:, None] * (b - a)
        pc = visible_pieces(s, panels, normal=panels["normal"][i])
        x = s[pc["point"]]
        sin = lambda q: ((q - x) @ t) / np.linalg.norm(q - x, axis=1)
        win = 0.5 * np.abs(sin(pc["qb"]) - sin(pc["qa"]))
        np.add.at(F[i], pc["panel"], 0.5 * wq[pc["point"]] * win)
    return F


def test_taut_distances_step():
    p = build_panels(STEP_G, 0.05)
    pts = np.array([[0, 0], [0.4, 0], [0.2, 0.4], [0, 0.4]], float)
    D = taut_distances(pts, pts, p)
    assert D[0, 2] == pytest.approx(np.sqrt(0.2), abs=1e-15)
    assert D[1, 3] == pytest.approx(np.sqrt(0.32), abs=1e-15)          # grazes r
    assert D[1, 2] == pytest.approx(np.sqrt(0.08) + 0.2, abs=1e-15)    # bends at r
    assert D[0, 3] == pytest.approx(0.4, abs=1e-15)                    # along the left wall
    assert np.allclose(D, D.T, rtol=0, atol=1e-15)


def test_taut_convex_is_hypot():
    p = build_box_panels(0.05)
    D = taut_distances(p["p0"], p["p1"], p)
    d = p["p0"][:, None, :] - p["p1"][None, :, :]
    assert np.array_equal(D, np.hypot(d[..., 0], d[..., 1]))


@pytest.mark.parametrize("h", [0.05, 0.02])
def test_step_pump_to_gate2(h):
    p = build_panels(STEP_G, h)
    F = view_factor_matrix(p)
    assert _block(p, F, "pump", "gate2") == pytest.approx(0.162570384968221, abs=1e-12)
    assert _block(p, F, "gate2", "pump") == pytest.approx(0.325140769936442, abs=1e-12)
    assert abs(_block(p, F, "gate1", "gate2")) < 1e-14


@pytest.mark.parametrize("g", ["step", "jt60sa"])
def test_reciprocity_and_rows(g):
    p = build_panels(STEP_G if g == "step" else JT_G, 0.02)
    F = view_factor_matrix(p)
    LF = p["length"][:, None] * F
    assert np.allclose(LF, LF.T, rtol=0, atol=1e-12 * LF.max())
    assert np.allclose(F.sum(axis=1), 1.0, rtol=0, atol=1e-12)
    assert F.min() >= -1e-14


def test_view_factors_match_quadrature():
    # step at mesh 0.1: every shadow line switches at a panel end, the integrand is
    # smooth per panel and Gauss is exact
    p = build_panels(STEP_G, 0.1)
    assert np.abs(view_factor_matrix(p) - quadrature_F(p, 16)).max() < 1e-12
    # JT-60SA: kinks inside panels, Gauss converges slowly towards the taut strings
    p = build_panels(JT_G, 0.05)
    F = view_factor_matrix(p)
    err = {n: np.abs(F - quadrature_F(p, n)).max() for n in (16, 64)}
    assert err[64] < err[16] and err[64] < 3e-5
