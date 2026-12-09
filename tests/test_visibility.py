from pathlib import Path

import numpy as np
import pytest

from radiosity.geometry import load_geometry
from radiosity.mesh import build_box_panels, build_panels
from radiosity.visibility import cells_inside, first_hit, inside_polygon, visible_pieces

ROOT = Path(__file__).resolve().parent.parent
STEP_G = load_geometry(ROOT / "geometries/step.toml")
STEP = build_panels(STEP_G, 0.05)
STEP1 = build_panels(STEP_G, 1.0)                     # one panel per edge
JT = build_panels(load_geometry(ROOT / "geometries/jt60sa_subdivertor.toml"), 0.05)
BOX = build_box_panels(0.05)


def piece_angles(points, pc):
    """Angle [rad] each piece subtends at its point."""
    x = points[pc["point"]]
    a, b = pc["qa"] - x, pc["qb"] - x
    return np.abs(np.arctan2(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0], np.sum(a * b, axis=1)))


def _random_inside(panels, k, seed=0):
    rng = np.random.default_rng(seed)
    ends = panels["p0"]
    lo, hi = ends.min(axis=0), ends.max(axis=0)
    pts = lo + (hi - lo) * rng.random((20 * k, 2))
    inside, _ = inside_polygon(pts, panels)
    return pts[inside][:k]


def test_inside_polygon_step():
    inside, on = inside_polygon(np.array([[0.1, 0.1], [0.3, 0.1], [0.1, 0.3], [0.3, 0.3],
                                          [0.5, 0.1], [0.2, 0.3], [0.4, 0.1]]), STEP)
    assert inside.tolist() == [True, True, True, False, False, False, False]
    assert on.tolist() == [False, False, False, False, False, True, True]


def test_first_hit_step():
    pos = np.array([[0.1, 0.35], [0.1, 0.1]])
    d = np.array([[1.0, -1.0], [1.0, 0.0]])
    d /= np.linalg.norm(d, axis=1)[:, None]
    i, t = first_hit(pos, d, STEP)
    assert t == pytest.approx([0.1 * np.sqrt(2), 0.3], abs=1e-15)
    assert STEP["segment"][i].tolist() == ["step", "gate1"]
    hit = pos + t[:, None] * d
    assert np.allclose(hit, [[0.2, 0.25], [0.4, 0.1]], atol=1e-15)
    for k in range(2):                                  # the hit point lies on panel i
        a, b = STEP["p0"][i[k]], STEP["p1"][i[k]]
        assert np.linalg.norm(hit[k] - a) + np.linalg.norm(b - hit[k]) == pytest.approx(STEP["length"][i[k]])


def test_first_hit_skips_own_panel():
    p = STEP
    k = np.flatnonzero(p["segment"] == "pump")[2]
    start = 0.5 * (p["p0"][k] + p["p1"][k])
    i, t = first_hit(start[None], np.array([[0.0, 1.0]]), p)
    assert p["segment"][i[0]] == "gate2" and t[0] == pytest.approx(0.4)


@pytest.mark.parametrize("panels", [STEP, STEP1], ids=["mesh0.05", "one-per-edge"])
def test_pieces_step_hand_values(panels):
    x = np.array([[0.1, 0.35]])
    pc = visible_pieces(x, panels)
    seg = panels["segment"][pc["panel"]]
    pump = seg == "pump"
    assert pc["qa"][pump][:, 0].min() == 0.0
    assert pc["qb"][pump][:, 0].max() == pytest.approx(1 / 3, abs=1e-12)
    assert np.sum(np.linalg.norm(pc["qb"][pump] - pc["qa"][pump], axis=1)) == pytest.approx(1 / 3, abs=1e-12)
    assert not np.any(seg == "gate1")
    hidden_h = (seg == "step") & (np.abs(pc["qa"][:, 1] - 0.2) < 1e-12) & (np.abs(pc["qb"][:, 1] - 0.2) < 1e-12)
    assert not hidden_h.any()
    for name in ("left", "gate2"):
        idx = np.flatnonzero(panels["segment"] == name)
        m = seg == name
        assert sorted(pc["panel"][m].tolist()) == idx.tolist()          # every panel, once
        assert np.array_equal(pc["qa"][m], panels["p0"][pc["panel"][m]])
        assert np.array_equal(pc["qb"][m], panels["p1"][pc["panel"][m]])
    assert piece_angles(x, pc).sum() == pytest.approx(2 * np.pi, abs=1e-12)


@pytest.mark.parametrize("panels", [STEP, JT], ids=["step", "jt60sa"])
def test_pieces_cover_all_directions(panels):
    pts = _random_inside(panels, 200)
    pc = visible_pieces(pts, panels)
    tot = np.bincount(pc["point"], weights=piece_angles(pts, pc), minlength=len(pts))
    assert np.allclose(tot, 2 * np.pi, rtol=0, atol=1e-12)
    # each of 360 directions from the first 5 points lies in exactly one piece
    psi = np.linspace(0, 2 * np.pi, 360, endpoint=False) + 1e-3
    e = np.stack([np.cos(psi), np.sin(psi)], axis=1)
    cross = lambda a, b: a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]
    for k in range(5):
        m = pc["point"] == k
        a, b = pc["qa"][m] - pts[k], pc["qb"][m] - pts[k]
        s = np.sign(cross(a, b))[:, None]               # inside the wedge from a to b
        inside = (s * cross(a[:, None, :], e[None]) >= 0) & (s * cross(e[None], b[:, None, :]) >= 0) \
            & (np.einsum("pi,qi->pq", a / np.linalg.norm(a, axis=1)[:, None]
                         + b / np.linalg.norm(b, axis=1)[:, None], e) > 0)   # bisector side
        assert np.all(inside.sum(axis=0) == 1)


@pytest.mark.parametrize("panels", [STEP, STEP1], ids=["mesh0.05", "one-per-edge"])
def test_pieces_cover_all_directions_on_corner_lines(panels):
    pts = np.array([[0.1, 0.2], [0.2, 0.1], [0.3, 0.1], [0.1, 0.3], [0.1, 0.1]])
    pc = visible_pieces(pts, panels)
    tot = np.bincount(pc["point"], weights=piece_angles(pts, pc), minlength=len(pts))
    assert np.allclose(tot, 2 * np.pi, rtol=0, atol=1e-12)


def test_pieces_from_gate_points():
    pts = np.column_stack([np.linspace(0.01, 0.19, 7), np.full(7, 0.4)])
    pc = visible_pieces(pts, STEP, normal=np.array([0.0, -1.0]))
    tot = np.bincount(pc["point"], weights=piece_angles(pts, pc), minlength=len(pts))
    assert np.allclose(tot, np.pi, rtol=0, atol=1e-12)
    assert not np.any(STEP["segment"][pc["panel"]] == "gate2")
    # from the middle of gate2 the pump is visible from x = 0 to x = 0.3 (ray through r)
    mid = visible_pieces(np.array([[0.1, 0.4]]), STEP, normal=np.array([0.0, -1.0]))
    pump = STEP["segment"][mid["panel"]] == "pump"
    assert mid["qa"][pump][:, 0].min() == 0.0
    assert mid["qb"][pump][:, 0].max() == pytest.approx(0.3, abs=1e-12)


def test_pieces_convex_are_whole_panels():
    pts = _random_inside(BOX, 50)
    pc = visible_pieces(pts, BOX)
    N = len(BOX["length"])
    assert len(pc["panel"]) == 50 * N
    assert np.all(np.bincount(pc["point"]) == N)
    assert np.array_equal(pc["qa"], BOX["p0"][pc["panel"]])
    assert np.array_equal(pc["qb"], BOX["p1"][pc["panel"]])


def test_cells_inside_step():
    edges = np.linspace(0.0, 0.4, 5)
    ok = cells_inside(STEP, edges, edges).reshape(4, 4)        # [iy, ix]
    expected = np.ones((4, 4), bool)
    expected[2:, 2:] = False
    assert np.array_equal(ok, expected)
    e = np.linspace(0.0, 0.5, 5)
    assert cells_inside(BOX, e, e).all()


def test_pieces_from_tilted_gate_never_see_own_line():
    """Gauss points on a diagonal gate are ~1e-17 m off its line; grazing rays must not
    see the gate's own panels."""
    g = JT["label"] == "gate1"
    n_g = JT["normal"][g][0]
    xq, _ = np.polynomial.legendre.leggauss(64)
    a, b = JT["p0"][g], JT["p1"][g]
    s = (0.5 * (a + b)[:, None, :] + 0.5 * xq[None, :, None] * (b - a)[:, None, :]).reshape(-1, 2)
    pc = visible_pieces(s, JT, normal=n_g)
    assert not np.any(g[pc["panel"]])
    tot = np.bincount(pc["point"], weights=piece_angles(s, pc), minlength=len(s))
    # a point 1e-16 m off the line, 1e-5 m from the gate's corner, sees that corner
    # 1e-11 rad off the half circle's edge: round-off, hence 1e-10
    assert np.allclose(tot, np.pi, rtol=0, atol=1e-10)


@pytest.mark.parametrize("gate", ["gate1", "gate2"])
def test_pieces_from_diagonal_gates_fine_mesh(gate):
    """Final review: at mesh 0.005 a gate Gauss point 1e-16 m off its diagonal line
    leaves a sliver ~1e-14 rad wide at the edge of the half circle, whose middle ray grazes
    along the gate and meets nothing. Such slivers see nothing worth counting."""
    p = build_panels(load_geometry(ROOT / "geometries/jt60sa_subdivertor.toml"), 0.005)
    g = p["label"] == gate
    xq, _ = np.polynomial.legendre.leggauss(16)
    a, b = p["p0"][g], p["p1"][g]
    s = (0.5 * (a + b)[:, None, :] + 0.5 * xq[None, :, None] * (b - a)[:, None, :]).reshape(-1, 2)
    pc = visible_pieces(s, p, normal=p["normal"][g][0])
    tot = np.bincount(pc["point"], weights=piece_angles(s, pc), minlength=len(s))
    assert np.allclose(tot, np.pi, rtol=0, atol=1e-10)


def test_pieces_memory_bounded(monkeypatch):
    """Final review: first_hit builds (rays x panels) arrays; with 64 points per chunk and
    ~2N rays per point that grew as N^2 (GBs at fine meshes). Chunks now keep rays x
    panels below visibility.MAX_RAYS_X_PANELS, with the same pieces."""
    import radiosity.visibility as vis
    p = build_box_panels(0.005)                       # N = 400 panels
    pts = _random_inside(p, 50)
    sizes, real = [], vis.first_hit

    def spy(pos, d, panels, **kw):
        sizes.append(len(pos) * len(panels["p0"]))
        return real(pos, d, panels, **kw)
    monkeypatch.setattr(vis, "first_hit", spy)
    pc = vis.visible_pieces(pts, p)
    assert max(sizes) <= vis.MAX_RAYS_X_PANELS
    monkeypatch.setattr(vis, "first_hit", real)
    ref = vis.visible_pieces(pts, p, chunk=64)
    for key in ("point", "panel", "qa", "qb"):
        assert np.array_equal(pc[key], ref[key]), key
