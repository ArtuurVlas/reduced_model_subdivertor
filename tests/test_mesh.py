import numpy as np
import pytest

from radiosity.mesh import build_box_mesh, build_box_panels, panels_from_segments


@pytest.fixture(scope="module")
def box():
    return build_box_panels(0.01)


def _total(panels, label):
    return panels["length"][panels["label"] == label].sum()


def test_label_lengths(box):
    assert _total(box, "pump") == pytest.approx(0.5, rel=1e-12)
    assert _total(box, "gate1") == pytest.approx(0.15, rel=1e-12)
    assert _total(box, "gate2") == pytest.approx(0.15, rel=1e-12)
    assert _total(box, "wall") == pytest.approx(1.2, rel=1e-12)
    assert box["length"].sum() == pytest.approx(2.0, rel=1e-12)


def test_labels_in_right_place(box):
    p0, p1, lab = box["p0"], box["p1"], box["label"]
    ends = lambda m: np.concatenate([p0[m], p1[m]])
    pump = ends(lab == "pump")
    assert np.allclose(pump[:, 1], 0.0, atol=1e-12)
    g1 = ends(lab == "gate1")
    assert np.allclose(g1[:, 1], 0.5, atol=1e-12)
    assert g1[:, 0].min() >= -1e-12 and g1[:, 0].max() <= 0.15 + 1e-12
    g2 = ends(lab == "gate2")
    assert np.allclose(g2[:, 1], 0.5, atol=1e-12)
    assert g2[:, 0].min() >= 0.35 - 1e-12 and g2[:, 0].max() <= 0.5 + 1e-12


def test_normals_inward_and_ccw(box):
    mid = 0.5 * (box["p0"] + box["p1"])
    to_centre = np.array([0.25, 0.25]) - mid
    assert np.all(np.sum(box["normal"] * to_centre, axis=1) > 0)
    t = box["tangent"]
    assert np.allclose(box["normal"], np.column_stack([-t[:, 1], t[:, 0]]), atol=1e-14)


def test_arc_length_ordering(box):
    assert box["s0"][0] == pytest.approx(0.0, abs=1e-12)
    assert box["s1"][-1] == pytest.approx(2.0, abs=1e-12)
    assert np.allclose(box["s1"][:-1], box["s0"][1:], atol=1e-12)


def test_mesh_size_controls_panels():
    coarse = build_box_panels(0.05)
    fine = build_box_panels(0.01)
    assert coarse["length"].max() <= 1.05 * 0.05
    assert fine["length"].max() <= 1.05 * 0.01
    assert len(fine["length"]) > len(coarse["length"])


def test_uneven_mesh_size_keeps_gate_edges():
    p = build_box_panels(0.035)
    assert _total(p, "gate1") == pytest.approx(0.15, rel=1e-12)
    assert _total(p, "gate2") == pytest.approx(0.15, rel=1e-12)
    # no top-wall panel has x=0.15 or x=0.35 strictly inside it
    top = (p["p0"][:, 1] > 0.5 - 1e-12) & (p["p1"][:, 1] > 0.5 - 1e-12)
    xmin = np.minimum(p["p0"][top, 0], p["p1"][top, 0])
    xmax = np.maximum(p["p0"][top, 0], p["p1"][top, 0])
    for xe in (0.15, 0.35):
        assert not np.any((xmin < xe - 1e-12) & (xmax > xe + 1e-12))


def test_panels_from_segments_single():
    p = panels_from_segments(np.array([[0.0, 0.0]]), np.array([[0.3, 0.0]]),
                             np.array(["wall"]))
    assert p["length"][0] == pytest.approx(0.3)
    assert np.allclose(p["tangent"][0], [1.0, 0.0])
    assert np.allclose(p["normal"][0], [0.0, 1.0])
    assert p["s0"][0] == 0.0 and p["s1"][0] == pytest.approx(0.3)


# ---- interior triangle mesh (moments step) ------------------------------------------

@pytest.fixture(scope="module")
def interior():
    return build_box_mesh(0.05)


def test_interior_mesh_area(interior):
    _, nodes, tri, _ = interior
    a, b, c = nodes[tri[:, 0]], nodes[tri[:, 1]], nodes[tri[:, 2]]
    area = 0.5 * np.abs((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0]))
    assert area.sum() == pytest.approx(0.25, rel=1e-12)
    assert np.all(area > 0)


def test_interior_mesh_conforms(interior):
    panels, nodes, _, on_boundary = interior
    ends = np.unique(np.round(np.concatenate([panels["p0"], panels["p1"]]), 12), axis=0)
    bnd = np.unique(np.round(nodes[on_boundary], 12), axis=0)
    assert bnd.shape == ends.shape and np.allclose(bnd, ends, atol=1e-12)
    # on_boundary is True exactly for nodes on the box sides
    x, y = nodes[:, 0], nodes[:, 1]
    side = (np.abs(x) < 1e-12) | (np.abs(x - 0.5) < 1e-12) | (np.abs(y) < 1e-12) | (np.abs(y - 0.5) < 1e-12)
    assert np.array_equal(on_boundary, side)


def test_interior_mesh_same_panels(interior):
    panels = interior[0]
    ref = build_box_panels(0.05)
    for key in ref:
        assert np.array_equal(panels[key], ref[key]), key


# ---- segments ----------------------------------------------------------------

def test_segments_in_right_place():
    p = build_box_panels(0.05)
    seg, a, b = p["segment"], p["p0"], p["p1"]
    at = lambda xy, value: np.all(np.abs(xy - value) < 1e-12)
    for name, axis, value in (("right", 0, 0.5), ("left", 0, 0.0), ("pump", 1, 0.0), ("top", 1, 0.5)):
        on = seg == name
        assert on.any() and at(a[on, axis], value) and at(b[on, axis], value), name
    top = seg == "top"
    assert np.all((a[top, 0] > 0.15 - 1e-12) & (a[top, 0] < 0.35 + 1e-12))
    wall = np.isin(seg, ["left", "right", "top"])
    assert np.all(p["label"][wall] == "wall") and np.all(p["label"][~wall] == seg[~wall])


def test_segment_lengths():
    p = build_box_panels(0.05)
    L = lambda name: p["length"][p["segment"] == name].sum()
    assert [L(s) for s in ("pump", "right", "top", "left")] == pytest.approx([0.5, 0.5, 0.2, 0.5], abs=1e-12)


def test_top_in_two_pieces_shares_name():
    p = build_box_panels(0.05, gate1=(0.1, 0.2), gate2=(0.3, 0.4))
    assert p["length"][p["segment"] == "top"].sum() == pytest.approx(0.3, abs=1e-12)


def test_segment_names_do_not_depend_on_mesh():
    assert set(build_box_panels(0.01)["segment"]) == set(build_box_panels(0.05)["segment"])


def test_panels_from_segments_default_segment():
    p = panels_from_segments(np.array([[0.0, 0.0]]), np.array([[0.3, 0.0]]), ["pump"])
    assert p["segment"].tolist() == ["pump"]


# ---- any polygon geometry ----------------------------------------------------

from pathlib import Path

from radiosity.geometry import load_geometry
from radiosity.mesh import build_mesh, build_panels

ROOT = Path(__file__).resolve().parent.parent


def test_step_panels_chain_ccw():
    p = build_panels(load_geometry(ROOT / "geometries/step.toml"), 0.05)
    assert np.allclose(np.roll(p["p0"], -1, axis=0), p["p1"], atol=1e-14)    # closed chain
    assert p["length"].sum() == pytest.approx(1.6, abs=1e-12)
    assert set(p["segment"]) == {"pump", "gate1", "step", "gate2", "left"}
    assert p["label"][p["segment"] == "step"].tolist() == ["wall"] * 8
    assert np.all(np.diff(p["s0"]) > 0) and p["s0"][0] == 0.0
    assert np.array_equal(p["p0"][0], [0.0, 0.0])


def test_jt60sa_mesh_area():
    g = load_geometry(ROOT / "geometries/jt60sa_subdivertor.toml")
    panels, nodes, tri, on_b = build_mesh(g, 0.02)
    a, b, c = (nodes[tri[:, k]] for k in range(3))
    u, v = b - a, c - a
    area = 0.5 * np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]).sum()
    assert area == pytest.approx(0.1191, abs=1e-4)
    assert np.allclose(np.roll(panels["p0"], -1, axis=0), panels["p1"], atol=1e-14)
    assert set(panels["label"]) == {"wall", "pump", "gate1", "gate2"}
    assert on_b.sum() == len(panels["length"])        # boundary nodes = panel end points


def test_finer_panels_at_chosen_corners():
    """mesh_size as a function of the corner: fine there, coarse elsewhere, same outline."""
    from radiosity.geometry import box_geometry
    from radiosity.mesh import build_mesh
    box = box_geometry()
    fine = build_mesh(box, lambda p: 0.005 if tuple(p) == (0.15, 0.5) else 0.05)[0]
    even = build_mesh(box, 0.05)[0]
    assert fine["length"].sum() == pytest.approx(even["length"].sum())
    at = np.hypot(*(fine["p0"] - [0.15, 0.5]).T) < 1e-9
    assert fine["length"][at][0] < 0.01
    assert fine["length"].max() > 0.03
