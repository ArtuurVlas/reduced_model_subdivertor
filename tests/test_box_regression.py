"""The box gives the same numbers as before the polygon geometry (tests/data/box_reference.npz)."""
from pathlib import Path

import numpy as np
import pytest

from montecarlo.tpmc import run_tpmc
from radiosity.moments import cell_average, moments, moments_on_mesh
from radiosity.solver import run_model

DATA = Path(__file__).resolve().parent / "data"
REF = np.load(DATA / "box_reference.npz")
GATES = {"gate1": [{"n": 1e19, "T": 500.0, "V": np.array([600.0, -600.0, 300.0])}],
         "gate2": [{"n": 3e19, "T": 300.0, "V": np.zeros(3)}]}


@pytest.fixture(scope="module")
def det():
    return run_model(0.05, 0.3, GATES)


def _close(a, ref, rtol):
    np.testing.assert_allclose(a, ref, rtol=rtol, atol=rtol * np.nanmax(np.abs(ref)))


def test_box_fluxes_unchanged(det):
    """To rounding: other processors and numpy versions differ by up to 1e-12."""
    p = det["panels"]
    for key in ("p0", "p1"):
        _close(p[key], REF[key], 1e-11)
    assert p["label"].tolist() == REF["label"].tolist()
    assert p["segment"].tolist() == REF["segment"].tolist()
    for key in ("F", "Y", "J", "Phi", "emitted", "arriving"):
        _close(det[key], REF[key], 1e-11)
    _close(det["pumped_fraction"], REF["pumped_fraction"], 1e-11)
    _close(det["leaving_fraction"]["gate1"], REF["leaving_gate1"], 1e-11)
    _close(det["leaving_fraction"]["gate2"], REF["leaving_gate2"], 1e-11)


def test_box_moments_unchanged(det):
    m = moments_on_mesh(det)
    # the same nodes, but gmsh versions number them differently
    x = REF["nodes"]
    order = np.linalg.norm(m["nodes"][:, None] - x[None], axis=2).argmin(0)
    assert sorted(order) == list(range(len(m["nodes"])))
    m = {k: m[k][order] for k in ("nodes", "n", "nu", "M")}
    _close(m["nodes"], x, 1e-11)
    side = np.any((x == 0.0) | (x == 0.5), axis=1)
    corner = np.all((x == 0.0) | (x == 0.5), axis=1)
    inner = ~side | corner                  # interior nodes and corners: same nudge as before
    for key in ("n", "nu", "M"):
        _close(m[key][inner], REF["m_" + key][inner], 1e-12)
    # side nodes sit on a panel junction, where the limit depends on the direction of
    # approach: the nudge now goes along the inward normal (was: toward the box centre),
    # so evaluate at the points the old code used
    old = x.copy()
    d = 0.25 - x[side]
    old[side] += 1e-9 * d / np.linalg.norm(d, axis=1)[:, None]
    m_old = moments(old, det)
    for key in ("n", "nu", "M"):
        _close(m_old[key][~side], REF["m_" + key][~side], 1e-12)
        # 1e-9 m from a panel junction: rounding of the junction (1e-13 m) turns the view of it by 1e-4 rad
        _close(m_old[key][side], REF["m_" + key][side], 1e-6)
    c = cell_average(det, 4, 4)
    for key in ("n", "u", "T", "p"):
        _close(c[key], REF["c_" + key], 1e-12)


def test_box_monte_carlo_unchanged(det):
    mc = run_tpmc(det["panels"], 0.3, GATES, n_particles=2000, seed=7, grid=(4, 4))
    assert mc["pumped_fraction"] == REF["mc_pumped_fraction"]
    assert np.array_equal(mc["arriving"], REF["mc_arriving"])
    for key in ("n", "u", "T", "p"):
        assert np.array_equal(np.isnan(mc["cells"][key]), np.isnan(REF["mc_" + key]))
        _close(mc["cells"][key], REF["mc_" + key], 1e-9)
