from pathlib import Path

import numpy as np
import pytest

from radiosity.geometry import box_geometry, load_geometry, segment_names

ROOT = Path(__file__).resolve().parent.parent
STEP_TEXT = (ROOT / "geometries" / "step.toml").read_text(encoding="utf-8")


def test_box_file_equals_box_geometry():
    a, b = load_geometry(ROOT / "geometries/box.toml"), box_geometry()
    assert np.array_equal(a["corners"], b["corners"])
    assert a["edge_segment"].tolist() == b["edge_segment"].tolist()
    assert segment_names(a, "wall", "pump") == ["pump", "right", "top", "left"]
    assert segment_names(a, "gate") == ["gate2", "gate1"]
    assert np.allclose(a["probe"], [0.25, 0.25])


def test_box_geometry_three_top_pieces_and_none():
    g = box_geometry(gate1=(0.1, 0.2), gate2=(0.3, 0.4))
    assert g["edge_segment"].tolist().count("top") == 3       # 0.5-0.4, 0.3-0.2, 0.1-0
    assert segment_names(g, "wall") == ["right", "top", "left"]
    assert "top" not in box_geometry(gate1=(0.0, 0.25), gate2=(0.25, 0.5))["edge_segment"]


def test_step_file():
    g = load_geometry(ROOT / "geometries/step.toml")
    assert g["corners"].tolist() == [[0, 0], [0.4, 0], [0.4, 0.2], [0.2, 0.2], [0.2, 0.4], [0, 0.4]]
    assert g["edge_segment"].tolist() == ["pump", "gate1", "step", "step", "gate2", "left"]
    assert np.allclose(g["probe"], [0.1, 0.1])


def test_jt60sa_file():
    g = load_geometry(ROOT / "geometries/jt60sa_subdivertor.toml")
    c = g["corners"]
    L = np.hypot(*(np.roll(c, -1, axis=0) - c).T)
    area = 0.5 * np.sum(c[:, 0] * np.roll(c[:, 1], -1) - np.roll(c[:, 0], -1) * c[:, 1])
    assert len(c) == 28 and area == pytest.approx(0.1191, abs=1e-4)
    assert L.sum() == pytest.approx(2.178, abs=1e-3) and L.min() == pytest.approx(0.0205, abs=5e-4)
    assert segment_names(g) == ["inner_wall", "pump", "outer_wall", "gate1", "dome", "gate2"]
    assert np.allclose(g["probe"], [2.300, -2.850])
    assert c[0].tolist() == pytest.approx([1.968, -2.485])


# Edits of the step file that make it invalid, and the message they must give
STEP_POINTS = """[[segment]]
name = "pump"
role = "pump"
points = [[0.0, 0.0]]"""
BAD = {
    "unknown key": [('title = "step', 'colour = "red"\ntitle = "step')],
    "unknown role": [('role = "wall"', 'role = "window"')],
    "bad unit": [('unit = "m"', 'unit = "cm"')],
    "too few edges": None,
    "zero-length edge": [("points = [[0.4, 0.2], [0.2, 0.2]]", "points = [[0.4, 0.2], [0.4, 0.2], [0.2, 0.2]]")],
    "bent gate": [("points = [[0.4, 0.0]]", "points = [[0.4, 0.0], [0.4, 0.1]]")],
    "gate name": [('name = "gate2"', 'name = "inlet"')],
    "duplicate name": [('name = "step"', 'name = "left"')],
    "crossing": [("points = [[0.4, 0.2], [0.2, 0.2]]", "points = [[0.4, 0.2], [-0.1, 0.2]]")],
    "clockwise": None,
    "probe outside": [("probe = [0.1, 0.1]", "probe = [0.3, 0.3]")],
}
MATCH = {
    "unknown key": "unknown key", "unknown role": "role", "bad unit": "unit",
    "too few edges": "3 edges", "zero-length edge": "zero-length",
    "bent gate": "gate1.*one straight edge", "gate name": "start with 'gate'",
    "duplicate name": "duplicate", "crossing": "cross", "clockwise": "counter-clockwise",
    "probe outside": "probe",
}


def _bad_text(case):
    if case == "too few edges":
        return ('title = "two"\nunit = "m"\n' + STEP_POINTS + '\n[[segment]]\nname = "left"\n'
                'role = "wall"\npoints = [[0.4, 0.0]]\n')
    if case == "clockwise":
        return ('title = "cw"\nunit = "m"\n[[segment]]\nname = "pump"\nrole = "pump"\n'
                'points = [[0.0, 0.0], [0.0, 0.4], [0.4, 0.4], [0.4, 0.0]]\n')
    text = STEP_TEXT
    for old, new in BAD[case]:
        assert old in text, f"{old!r} not in step.toml"
        text = text.replace(old, new, 1)
    return text


@pytest.mark.parametrize("case", list(BAD))
def test_bad_geometry(tmp_path, case):
    path = tmp_path / "bad_shape.toml"
    path.write_text(_bad_text(case), encoding="utf-8")
    with pytest.raises(ValueError, match=f"bad_shape.toml.*{MATCH[case]}"):
        load_geometry(path)
