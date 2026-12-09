"""The box gives the same numbers as before the polygon geometry (tests/data/box_reference.npz)."""
from pathlib import Path

import numpy as np
import pytest

from montecarlo.tpmc import run_tpmc
from radiosity.moments import cell_average, moments_on_mesh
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


def test_box_fluxes_bit_identical(det):
    p = det["panels"]
    for key in ("p0", "p1"):
        assert np.array_equal(p[key], REF[key]), key
    assert p["label"].tolist() == REF["label"].tolist()
    assert p["segment"].tolist() == REF["segment"].tolist()
    for key in ("F", "Y", "J", "Phi", "emitted", "arriving"):
        assert np.array_equal(det[key], REF[key]), key
    assert det["pumped_fraction"] == REF["pumped_fraction"]
    assert det["leaving_fraction"]["gate1"] == REF["leaving_gate1"]
    assert det["leaving_fraction"]["gate2"] == REF["leaving_gate2"]


def test_box_moments_unchanged(det):
    m = moments_on_mesh(det)
    assert np.array_equal(m["nodes"], REF["nodes"])
    for key in ("n", "nu", "M"):
        _close(m[key], REF["m_" + key], 1e-12)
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
