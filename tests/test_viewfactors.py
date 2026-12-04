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
