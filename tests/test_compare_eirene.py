"""
Error of the reduced sub-divertor model against EIRENE: on made-up data, and on the real run.
"""
import re
from pathlib import Path
from types import SimpleNamespace

import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.collections import PolyCollection

from eirene_error import (average_over_panels, average_over_triangles, check_same_inflow, error_percent,
                          error_summary)

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT.parent / "solps-iter/runs/JT60SA_narrow_Donly/shielded_subdivertor"
KB = 1.380649e-23
MASS = 6.7e-27
CASE_TOML = """
[run]
mesh = 0
results = 0
moments = 0
compare = 0
compare_moments = 0
save = 0
[model]
geometry = "%s"
mesh_size = 0.007
zeta = 0.3
T_wall = 300.0
[gate1]
absorbance = 0.5
maxwellians = [ { n = 1e19, T = 300.0, V = [0.0, 0.0, 0.0] } ]
[gate2]
absorbance = 0.5
maxwellians = [ { n = 1e19, T = 300.0, V = [0.0, 0.0, 0.0] } ]
[montecarlo]
particles = 20
seed = 1
grid = 1
"""


def gas(points):
    """Maxwellian gas: density linear in x, 300 K, flow (100, 50, 0) m/s."""
    n = 1e19 * (1 + points[:, 0])
    u = np.array([100.0, 50.0, 0.0])
    M = n[:, None, None] * (KB * 300.0 * np.eye(3) + MASS * np.outer(u, u))
    return {"n": n, "nu": n[:, None] * u, "M": M}


def test_average_over_triangles():
    corners = np.array([[[0, 0], [1, 0], [0, 1]], [[1, 0], [1, 1], [0, 1]]], float)
    a = average_over_triangles(gas, corners, MASS)
    np.testing.assert_allclose(a["n"], 1e19 * (1 + np.array([1, 2]) / 3))         # linear: value at the centre
    np.testing.assert_allclose(a["T"], 300.0)                                     # without the flow energy
    np.testing.assert_allclose(a["p"], a["n"] * KB * 300.0)
    np.testing.assert_allclose(a["speed"], np.hypot(100, 50))


def test_average_over_panels_that_do_not_line_up():
    eirene = SimpleNamespace(segment=np.array(["a", "a", "b"]), length=np.array([1.0, 3.0, 2.0]))
    reduced = {"panels": {"segment": np.array(["a", "a", "b"]), "length": np.array([2.0, 2.0, 1.0])},
               "Phi": np.array([10.0, 20.0, 7.0])}
    np.testing.assert_allclose(average_over_panels(reduced, eirene), [10.0, (10 * 1 + 20 * 2) / 3, 7.0])


def test_unknown_segment_is_an_error():
    eirene = SimpleNamespace(segment=np.array(["dome"]), length=np.array([1.0]))
    reduced = {"panels": {"segment": np.array(["top"]), "length": np.array([1.0])}, "Phi": np.array([1.0])}
    with pytest.raises(ValueError, match="dome"):
        average_over_panels(reduced, eirene)


def test_error_sign_scale_and_weights():
    e = error_percent(np.array([1.1, 1.8]), np.array([1.0, 2.0]))
    np.testing.assert_allclose(e, [10.0, -10.0])                                  # positive: reduced model too high
    np.testing.assert_allclose(error_percent(np.array([1.0]), np.array([0.0]), scale=4.0), [25.0])
    mean, rms, largest = error_summary(np.array([1.0, -3.0]), np.array([3.0, 1.0]))
    assert (mean, largest) == (pytest.approx(0.0), -3.0)
    assert rms == pytest.approx(np.sqrt(3.0))


def test_different_inflow_is_an_error():
    check_same_inflow({"gate1": 1.0, "gate2": 2.0}, {"gate1": 1.0005, "gate2": 2.0})
    with pytest.raises(ValueError, match="gate2"):
        check_same_inflow({"gate1": 1.0, "gate2": 2.0}, {"gate1": 1.0, "gate2": 2.1})
    with pytest.raises(ValueError, match="gate2"):
        check_same_inflow({"gate1": 1.0, "gate2": 2.0}, {"gate1": 1.0})


@pytest.mark.skipif(not (RUN / "fort.44").exists(), reason="EIRENE run not present")
def test_real_run(tmp_path, monkeypatch):
    """Both gates n = 1e19 m^-3, 300 K, absorbance 0.5; zeta 0.3: the models agree."""
    monkeypatch.setattr(plt, "show", lambda *a, **k: None)
    monkeypatch.delenv("VSCODE_IPC_HOOK_CLI", raising=False)
    case = tmp_path / "case.toml"
    case.write_text(CASE_TOML % (ROOT / "geometries/jt60sa_subdivertor.toml").as_posix())
    script = (ROOT / "compare_eirene.py").read_text()
    script, k = re.subn(r"^case_reduced = .*$", lambda m: f"case_reduced = {str(case)!r}", script, flags=re.M)
    assert k == 1
    g = {"__file__": str(ROOT / "compare_eirene.py"), "__name__": "script_under_test"}
    try:
        exec(compile(script, "compare_eirene.py", "exec"), g)
        for name, limit in (("n", 0.1), ("p", 0.1), ("T", 0.1), ("speed", 0.3)):
            assert error_summary(g["errors"][name], g["area"])[1] < limit
        assert len(g["errors"]["Phi"]) == 58 and np.abs(g["errors"]["Phi"]).max() < 1.0
        assert {p.name for p in tmp_path.glob("*.png")} == {"error_maps.png", "error_fluxes.png"}
        limits = [c.get_clim() for ax in g["axs"] for c in ax.collections if isinstance(c, PolyCollection)]
        assert len(limits) == 4 and all(low == -high for low, high in limits)
    finally:
        plt.close("all")
