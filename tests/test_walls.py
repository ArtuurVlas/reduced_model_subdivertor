import numpy as np
import pytest

from radiosity.mesh import build_box_panels
from radiosity.walls import mean_wall_temperature, panel_temperatures, wall_segments

MIXED = {"pump": 77.0, "right": 450.0, "top": 300.0, "left": 300.0}


@pytest.fixture(scope="module")
def box():
    return build_box_panels(0.05)


def _gate(panels):
    return np.char.startswith(panels["label"].astype(str), "gate")


def test_wall_segments_box(box):
    assert wall_segments(box) == ["pump", "right", "top", "left"]


def test_wall_segments_no_top():
    p = build_box_panels(0.05, gate1=(0.0, 0.25), gate2=(0.25, 0.5))
    assert wall_segments(p) == ["pump", "right", "left"]
    with pytest.raises(ValueError, match="top"):
        panel_temperatures(p, {"pump": 1.0, "right": 1.0, "top": 1.0, "left": 1.0})


def test_number_sets_every_wall(box):
    T, Tp = panel_temperatures(box, 450.0)
    assert T == {s: 450.0 for s in wall_segments(box)}
    assert np.all(Tp[~_gate(box)] == 450.0) and np.all(np.isnan(Tp[_gate(box)]))


def test_table_per_segment(box):
    T, Tp = panel_temperatures(box, MIXED)
    assert T == MIXED
    for s, t in MIXED.items():
        assert np.all(Tp[box["segment"] == s] == t)
    assert np.all(np.isnan(Tp[_gate(box)]))


def test_ints_accepted(box):
    T, _ = panel_temperatures(box, {"pump": 77, "right": 450, "top": 300, "left": 300})
    assert all(type(t) is float for t in T.values())
    assert type(panel_temperatures(box, np.float32(300))[0]["pump"]) is float


def test_missing_segment(box):
    with pytest.raises(ValueError, match="T_wall.*left"):
        panel_temperatures(box, {"pump": 77.0, "right": 450.0, "top": 300.0})


def test_unknown_segment(box):
    with pytest.raises(ValueError, match="T_wall.*gate1"):
        panel_temperatures(box, MIXED | {"gate1": 300.0})


@pytest.mark.parametrize("T", [0.0, -1.0, float("nan"), float("inf")])
def test_bad_temperature(box, T):
    with pytest.raises(ValueError, match="T_wall"):
        panel_temperatures(box, T)
    with pytest.raises(ValueError, match="T_wall.*right"):
        panel_temperatures(box, MIXED | {"right": T})


def test_no_segment_field(box):
    p = {k: v for k, v in box.items() if k != "segment"}
    T, Tp = panel_temperatures(p, 300.0)
    assert T == {"pump": 300.0, "wall": 300.0}
    assert np.all(Tp[~_gate(p)] == 300.0)


def test_mean_wall_temperature(box):
    _, Tp = panel_temperatures(box, MIXED)
    expected = (77 * 0.5 + 450 * 0.5 + 300 * 0.2 + 300 * 0.5) / 1.7
    assert mean_wall_temperature(box, Tp) == pytest.approx(expected, rel=1e-12)


def test_gate_panels_take_T_gate(box):
    _, T = panel_temperatures(box, 300.0, {"gate1": 450.0, "gate2": np.nan})
    assert np.all(T[box["label"] == "gate1"] == 450.0)
    assert np.all(np.isnan(T[box["label"] == "gate2"]))
