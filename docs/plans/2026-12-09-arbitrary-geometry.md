# Arbitrary (polygon) geometry Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Run the free-molecular model (deterministic and TPMC) on any closed simple polygon read from a geometry file, first of all the JT-60SA sub-divertor, with exact shadowing, while the box keeps giving the same numbers.

**Architecture:** A geometry file (corner points + named segments with role wall/pump/gate) replaces the corner list that is hard-coded in the box mesher; the box becomes `box_geometry()` / `geometries/box.toml`. One new module `radiosity/visibility.py` answers "what sees what" (point in polygon, first hit of a ray, visible pieces of every panel from a point, cells fully inside, taut-string distances). The existing formulas stay as they are and are fed the visible part of a panel [q_a, q_b] instead of the whole panel [p0, p1]; the crossed-string rule is fed taut-string distances instead of straight ones. Derivations go into `derivation.md` before the code that uses them.

**Tech Stack:** Python 3.13 (WinPython), numpy, scipy, gmsh, matplotlib, pytest. `PY="/c/Workdir/Programs/WinPython 3.13/WPy64-313130/python/python.exe"` (Git Bash; quote it).

**Spec:** docs/specs/2026-12-09-arbitrary-geometry-design.md

## Global Constraints

- **Box unchanged:** against `tests/data/box_reference.npz` (made in Task 2 from the code before any change): panels, F, Y, J, Phi, emitted, arriving, pumped and leaving fractions bit-identical (`np.array_equal`); moments `rtol=1e-12`; MC fractions and arriving identical, MC cells `rtol=1e-9`.
- **Extension, not rewrite:** existing functions change only where the box assumption sits; new ideas go in new, clearly named functions. Signatures of existing public functions stay valid (new arguments are keyword arguments with a default that means "box" or "compute it").
- **Every formula in the code is in `derivation.md`.** Tasks 3 and 5 write the derivations; the code tasks that use them come after the user's OK.
- **Existing tests pass unchanged**, except exactly these edits (Task 9): `test_walls_match_box` (rewritten: the T_wall names come from the box geometry), the `"box centre"` text in `test_results_and_moments` and `test_save_writes_folder` (now `"probe"`), and `test_all_off_computes_nothing` (forbids `build_mesh` instead of the removed `run.build_box_mesh`).
- Labels: role pump -> `"pump"`, role gate -> the segment name (must start with `gate`), role wall -> `"wall"`; `segment` = the segment name.
- The names `left`, `right`, `top` and the numbers 0.25 / 0.5 as box sizes appear only in `box_geometry`, `geometries/box.toml`, `case.toml`, tests and docs.
- A bad geometry file is a `ValueError` naming the file and the problem; never accepted silently.
- Flat slab (extruded in z); gate drift V in the global (x, y) = (R, Z) frame, as now.
- Comments few and short (user preference). Stop after each task for the user's OK.

## Review Focus

1. **Rays and strings exactly through a corner** (a string grazing the reflex corner, a point collinear with an edge): lengths and angles must come out right, no piece lost or doubled. Tests: Task 6 `test_step_pump_to_gate2` (its string b–d grazes the corner); Task 4 `test_pieces_cover_all_directions_on_corner_lines`.
2. **Nearly collinear corners** (JT-60SA v51..v55, 0.1 mm decimals) appear as very slightly reflex corners: taut strings, visibility and the mesh must not break. Tests: Task 6 `test_jt60sa_reciprocity_and_rows`; Task 7 `test_uniform_maxwellian[jt60sa]`.
3. **Mesh nodes on corners, including reflex ones**, as moment points (limit from inside): finite values. Test: Task 7 `test_moments_on_mesh_finite[jt60sa]`.
4. **A gate partly hidden from a point**: gate moments over its visible part only. Test: Task 7 `test_uniform_maxwellian[step]` at points in the upper arm, where gate1 is hidden.
5. **Geometry in mm with a probe**: everything converted to m, probe checked inside. Tests: Task 1 `test_jt60sa_file`, `test_bad_geometry[probe outside]`.

---

## Test shapes (used throughout)

`geometries/step.toml` (unit m, an L with one reflex corner r = (0.2, 0.2), probe (0.1, 0.1)):

| segment | role | points (runs to next segment's first point) |
|---|---|---|
| pump | pump | (0, 0) -> (0.4, 0) |
| gate1 | gate | (0.4, 0) -> (0.4, 0.2) |
| step | wall | (0.4, 0.2), (0.2, 0.2) -> (0.2, 0.4) |
| gate2 | gate | (0.2, 0.4) -> (0, 0.4) |
| left | wall | (0, 0.4) -> (0, 0) |

Hand values (used in Tasks 3–7):
- Taut strings, pump a=(0,0), b=(0.4,0); gate2 c=(0.2,0.4), d=(0,0.4): |ac| = sqrt(0.2) (straight), |bd| = sqrt(0.32) (straight, grazes r), |bc| = sqrt(0.08) + 0.2 (bends at r), |ad| = 0.4 (along the left wall).
- F(pump -> gate2) = (sqrt(0.2) + sqrt(0.32) − sqrt(0.08) − 0.6) / 0.8 = 0.162570384968221 (unobstructed it would be 0.2071067811865475); F(gate2 -> pump) = 0.325140769936442.
- F(gate1 -> gate2) = 0 (fully hidden behind r).
- From x = (0.1, 0.35): the pump is visible from (0, 0) to (1/3, 0); gate1 and the horizontal step edge are not visible; the left wall, gate2 and the vertical step edge are visible in full.

`geometries/jt60sa_subdivertor.toml` (unit mm), from `c:\Users\u0191071\solps-iter\runs\JT60SA_narrow_Donly\baserun\jt60sav6_03122020.ogr` (copy the numbers from the file; vertex names in comments):
`inner_wall` v36..v45, `pump` v46 -> v47, `outer_wall` v47..v56, `gate1` v57 -> d3, `dome` d3, d4, d5, d6, `gate2` d0 -> v36; probe (2300, −2850) mm. Expected: 27 edges, signed area 0.121 m² (±0.001), perimeter 2.26 m (±0.01), shortest edge 0.0205 m (±0.0005).

---

### Task 1: Geometry files and reader

**Files:**
- Create: `radiosity/geometry.py`, `geometries/box.toml`, `geometries/step.toml`, `geometries/jt60sa_subdivertor.toml`
- Test: `tests/test_geometry.py`

**Interfaces:**
- Produces:
  - `load_geometry(path) -> dict` with keys `"title"` (str), `"path"` (Path or None), `"segments"` (list of `{"name": str, "role": str, "points": (k, 2) float [m]}` in file order), `"corners"` ((K, 2) [m], each corner once, counter-clockwise, first = first point of the first segment), `"edge_segment"` ((K,) str: segment name of the edge from corner k to corner k+1, cyclic), `"probe"` ((2,) [m] or None).
  - `box_geometry(width=0.5, height=0.5, gate1=(0.0, 0.15), gate2=(0.35, 0.5)) -> dict` (same keys; title `"box"`, path None, probe (width/2, height/2); corners exactly as `_mesh_box` builds them today: (0,0), (W,0), then the top break points right to left, duplicates removed; segment names pump, right, gate2, top, gate1, left, with `top` absent when the gates leave no wall between them, and two pieces of top named `top` both, as today).
  - `check_geometry(geometry, where) -> None`: raises `ValueError(f"{where}: <problem>")`.
  - `segment_names(geometry, *roles) -> list[str]`: names in file order, all if no roles given.

- [ ] **Step 1: Write the failing tests** (in `tests/test_geometry.py`)

```python
def test_box_file_equals_box_geometry():
    a, b = load_geometry(ROOT / "geometries/box.toml"), box_geometry()
    assert np.array_equal(a["corners"], b["corners"])
    assert a["edge_segment"].tolist() == b["edge_segment"].tolist()
    assert segment_names(a, "wall", "pump") == ["pump", "right", "top", "left"]
    assert segment_names(a, "gate") == ["gate2", "gate1"]
    assert np.allclose(a["probe"], [0.25, 0.25])

def test_box_geometry_two_top_pieces_and_none():
    g = box_geometry(gate1=(0.1, 0.2), gate2=(0.3, 0.4))
    assert g["edge_segment"].tolist().count("top") == 2
    assert "top" not in box_geometry(gate1=(0.0, 0.25), gate2=(0.25, 0.5))["edge_segment"]

def test_step_file():
    g = load_geometry(ROOT / "geometries/step.toml")
    assert g["corners"].tolist() == [[0, 0], [0.4, 0], [0.4, 0.2], [0.2, 0.2], [0.2, 0.4], [0, 0.4]]
    assert g["edge_segment"].tolist() == ["pump", "gate1", "step", "step", "gate2", "left"]

def test_jt60sa_file():
    g = load_geometry(ROOT / "geometries/jt60sa_subdivertor.toml")
    c = g["corners"]; e = np.roll(c, -1, axis=0) - c
    L = np.hypot(*e.T)
    area = 0.5 * np.sum(c[:, 0] * np.roll(c[:, 1], -1) - np.roll(c[:, 0], -1) * c[:, 1])
    assert len(c) == 27 and area == pytest.approx(0.121, abs=1e-3)
    assert L.sum() == pytest.approx(2.26, abs=0.01) and L.min() == pytest.approx(0.0205, abs=5e-4)
    assert segment_names(g) == ["inner_wall", "pump", "outer_wall", "gate1", "dome", "gate2"]
    assert np.allclose(g["probe"], [2.300, -2.850])
    assert c[0].tolist() == pytest.approx([1.922, -2.480])
```

`test_bad_geometry` is parametrized over small TOML texts written to `tmp_path` (start from the step file text and edit it), each expecting `ValueError` whose message contains the file name and matches:

| id | edit | match |
|---|---|---|
| unknown key | add `colour = "red"` | `unknown key` |
| unknown role | role `"wall"` -> `"window"` | `role` |
| bad unit | `unit = "cm"` | `unit` |
| too few edges | only two corners | `3 edges` |
| zero-length edge | repeat a corner | `zero-length` |
| bent gate | gate1 with two points | `gate1.*one straight edge` |
| gate name | gate segment named `inlet` | `start with 'gate'` |
| duplicate name | two segments named `left` | `duplicate` |
| crossing | swap two corners so edges cross | `cross` |
| clockwise | reverse the corner order | `counter-clockwise` |
| probe outside | `probe = [0.3, 0.3]` | `probe` |

- [ ] **Step 2: Run to see them fail**

Run: `"$PY" -m pytest -q tests/test_geometry.py`
Expected: FAIL, `ModuleNotFoundError: radiosity.geometry`.

- [ ] **Step 3: Write the three geometry files and implement `radiosity/geometry.py`**

TOML format as in the spec (section 1); `title`, `unit`, optional `probe`, `[[segment]]` with `name`, `role`, `points`. Convert with factor 1e-3 for mm. Crossing test: every pair of non-adjacent edges must not intersect (closed segments); adjacent edges must not overlap. Probe inside: even-odd ray test on the corners (Task 4's `inside_polygon` works on panels; here a small private helper on corners is fine).

- [ ] **Step 4: Run the tests**

Run: `"$PY" -m pytest -q tests/test_geometry.py`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add radiosity/geometry.py geometries tests/test_geometry.py
git commit -m "Geometry files: box, step and JT-60SA sub-divertor, with checks"
```

---

### Task 2: Box reference, then panels and mesh from a geometry

**Files:**
- Create: `tests/data/make_box_reference.py`, `tests/data/box_reference.npz`, `tests/test_box_regression.py`
- Modify: `radiosity/mesh.py` (`_mesh_box` -> `_mesh_polygon`; remove `_arc_position` and the centre flip)
- Test: `tests/test_mesh.py`

**Interfaces:**
- Consumes: `box_geometry`, `load_geometry` (Task 1).
- Produces: `build_panels(geometry, mesh_size) -> panels`; `build_mesh(geometry, mesh_size) -> (panels, nodes, triangles, on_boundary)`; `build_box_panels(...)`, `build_box_mesh(...)` unchanged signatures, now `build_panels(box_geometry(...), mesh_size)` etc. `box_reference.npz` keys listed in Step 1.

- [ ] **Step 1: Make the reference with the code as it is now (before any change in this task)**

`tests/data/make_box_reference.py` writes `tests/data/box_reference.npz` with, for `r = run_model(0.05)` (default gates, zeta 0.3, T_wall 300): `p0, p1, label, segment, F, Y, J, Phi, emitted, arriving, pumped_fraction, leaving_gate1, leaving_gate2`; for `m = moments_on_mesh(r)`: `nodes, m_n, m_nu, m_M`; for `c = cell_average(r, 4, 4)`: `c_n, c_u, c_T, c_p`; for `mc = run_tpmc(r["panels"], 0.3, None, n_particles=2000, seed=7, grid=(4, 4))`: `mc_pumped_fraction, mc_arriving, mc_n, mc_u, mc_T, mc_p`. Its docstring says it was run once, at the commit before Task 2's code change.

Run: `"$PY" tests/data/make_box_reference.py`
Expected: `tests/data/box_reference.npz` written; no other file changed (`git status`).

- [ ] **Step 2: Write `tests/test_box_regression.py`** with three tests: `test_box_fluxes_bit_identical` (`np.array_equal` on panels, F, Y, J, Phi, emitted, arriving; `==` on fractions), `test_box_moments_unchanged` (`rtol=1e-12`, `atol=1e-12 * max|ref|`), `test_box_monte_carlo_unchanged` (fractions and arriving equal, cells `rtol=1e-9`, NaN positions equal). Plus in `tests/test_mesh.py`:

```python
def test_step_panels_chain_ccw():
    p = build_panels(load_geometry(ROOT / "geometries/step.toml"), 0.05)
    assert np.allclose(np.roll(p["p0"], -1, axis=0), p["p1"])           # closed chain
    assert p["length"].sum() == pytest.approx(1.6, abs=1e-12)
    assert set(p["segment"]) == {"pump", "gate1", "step", "gate2", "left"}
    assert p["label"][p["segment"] == "step"].tolist() == ["wall"] * 8
    assert np.all(np.diff(p["s0"]) > 0) and p["s0"][0] == 0.0

def test_jt60sa_mesh_area():
    g = load_geometry(ROOT / "geometries/jt60sa_subdivertor.toml")
    panels, nodes, tri, on_b = build_mesh(g, 0.02)
    a, b, c = (nodes[tri[:, k]] for k in range(3))
    area = 0.5 * np.abs(np.cross(b - a, c - a)).sum()
    assert area == pytest.approx(0.121, abs=1e-3)
    assert np.allclose(np.roll(panels["p0"], -1, axis=0), panels["p1"])
```

- [ ] **Step 3: Run them**

Run: `"$PY" -m pytest -q tests/test_box_regression.py tests/test_mesh.py`
Expected: the three regression tests PASS (nothing changed yet); the two new mesh tests FAIL (`build_panels` not defined).

- [ ] **Step 4: Implement `_mesh_polygon(geometry, mesh_size, interior)` in `radiosity/mesh.py`**

The gmsh part of `_mesh_box` with `geometry["corners"]` and `geometry["edge_segment"]` in place of `corners` / `segments`, labels from the roles. Each panel runs in the direction of its edge (flip a line element whose direction opposes its edge); order by (edge index, distance from the edge's first corner). `on_boundary`: node within 1e-12 m of a panel. Keep the gmsh calls in the same order as today so the box mesh is the same.

- [ ] **Step 5: Run the whole suite**

Run: `"$PY" -m pytest -q`
Expected: PASS (all, including the regression tests and every existing mesh test).

- [ ] **Step 6: Commit**

```bash
git add radiosity/mesh.py tests/data tests/test_box_regression.py tests/test_mesh.py
git commit -m "Mesh any polygon geometry; the box is one of them (reference kept)"
```

---

### Task 3: Derivation A — visibility (shown to the user before Task 4)

**Files:**
- Modify: `derivation.md` (new section "Arbitrary polygon geometry", parts 1, 2, 4, 5 of spec section 7; a pointer in "2D (extruded) box" that its crossed-string rule is the convex special case)

- [ ] **Step 1: Write parts 1, 2, 4, 5** with the step shape as the worked example:
  1. What changes, what not: kernel, emission laws, moment integrals unchanged; only "which panel does direction phi from x hit first".
  2. Visible pieces from a point: critical directions = directions to panel end points; between two neighbours one middle ray decides the panel (nothing can start or stop being seen in between, because seen/hidden changes only where a ray grazes an end point); pieces as sub-segments [q_a, q_b]; they cover 2 pi once (pi from a boundary point). Worked example: x = (0.1, 0.35), pump piece (0, 0)–(1/3, 0) (the ray through r), angles of all pieces summing to 2 pi.
  4. Gate view factors and moments over pieces: same expressions with q_a, q_b in place of p0, p1; why the gate factors still sum to 1 at every gate point (pieces tile the half-plane, H(pi/2) − H(−pi/2) = 1).
  5. Monte Carlo: first hit = smallest positive ray parameter over all panels; the start panel is excluded by t > eps.

- [ ] **Step 2: Check every number in it** with a short script in the scratchpad (not committed).
Expected: all hand values in the text reproduce to the digits shown.

- [ ] **Step 3: Commit, then stop for the user's review**

```bash
git add derivation.md
git commit -m "Derivation: visibility in a polygon (visible pieces, gates, moments, MC)"
```

---

### Task 4: Visibility module

**Files:**
- Create: `radiosity/visibility.py`
- Test: `tests/test_visibility.py`

**Interfaces:**
- Consumes: panels (`build_panels`, Task 2).
- Produces:
  - `inside_polygon(points, panels, tol=1e-12) -> (inside (M,) bool, on_boundary (M,) bool)`; `inside` is strictly inside.
  - `first_hit(pos, d, panels, eps=1e-9) -> (i (m,) int, t (m,) float)`: panel index and distance [m] of the first crossing with t > eps; `i = -1`, `t = inf` if none.
  - `visible_pieces(points, panels, normal=None) -> dict` of flat arrays: `"point"` (P,) int, `"panel"` (P,) int, `"qa"`, `"qb"` (P, 2) [m], q_a nearer p0 along the tangent. `normal=None`: points strictly inside, all directions. `normal` (2,): points on one straight boundary edge with this inward normal; only directions with e·normal >= 0; panels on that line never seen. Contiguous intervals of one panel merged; a fully visible panel gives exactly `qa = p0`, `qb = p1` (copied, not recomputed).
  - `cells_inside(panels, x_edges, y_edges) -> (ny * nx,) bool`, index `iy * nx + ix`: all four corners inside or on the boundary and no panel passes through the open cell.

- [ ] **Step 1: Write the failing tests**

```python
STEP = build_panels(load_geometry(ROOT / "geometries/step.toml"), 0.05)

def piece_angles(points, pc):
    """Angle [rad] each piece subtends at its point."""
    x = points[pc["point"]]
    a, b = pc["qa"] - x, pc["qb"] - x
    return np.abs(np.arctan2(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0], np.sum(a * b, axis=1)))
```

- `test_inside_polygon_step`: (0.1, 0.1), (0.3, 0.1), (0.1, 0.3) inside; (0.3, 0.3) and (0.5, 0.1) outside; (0.2, 0.3), (0.4, 0.1) on the boundary.
- `test_first_hit_step`: from (0.1, 0.35) along (1, −1)/sqrt(2): the vertical step edge at (0.2, 0.25), t = 0.1·sqrt(2). From (0.1, 0.1) along (1, 0): gate1 at (0.4, 0.1), t = 0.3.
- `test_pieces_step_hand_values`: from (0.1, 0.35): pump pieces span exactly (0, 0) to (1/3, 0) (`atol=1e-12`); no piece on gate1 or on the horizontal step panels; left, gate2 and vertical step panels each one piece equal to the whole panel (`np.array_equal`).
- `test_pieces_cover_all_directions`: on step and JT-60SA (mesh 0.05), 200 random inside points: angles sum to 2 pi (`abs=1e-12`), no two pieces of one point overlap in angle.
- `test_pieces_cover_all_directions_on_corner_lines`: points on lines through r and other corners: (0.1, 0.2), (0.2, 0.1) (edge lines extended), (0.3, 0.1), (0.1, 0.3) (line through (0.4, 0), r, (0, 0.4)), (0.1, 0.1) (line through (0, 0) and r): angles sum to 2 pi (`abs=1e-12`).
- `test_pieces_from_gate_points`: points on gate2 with `normal=(0, -1)`: sum pi, no piece on gate2's own panels.
- `test_pieces_convex_are_whole_panels`: box (mesh 0.05), 50 inside points: exactly one piece per panel, `qa == p0`, `qb == p1` exactly.
- `test_cells_inside_step`: 4 x 4 grid over the step's bounding box (0.1 cells): the 4 cells with x > 0.2 and y > 0.2 False, the other 12 True; box: all True.

- [ ] **Step 2: Run to see them fail**

Run: `"$PY" -m pytest -q tests/test_visibility.py`
Expected: FAIL, `ModuleNotFoundError: radiosity.visibility`.

- [ ] **Step 3: Implement `radiosity/visibility.py`** as derived in `derivation.md` part 2. Work in chunks over points to bound memory (builder's call). Ties at corners: any consistent rule; zero-width intervals dropped.

- [ ] **Step 4: Run the tests and the suite**

Run: `"$PY" -m pytest -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add radiosity/visibility.py tests/test_visibility.py
git commit -m "Visibility: inside test, first hit, visible pieces, cells inside"
```

---

### Task 5: Derivation B — taut strings (shown to the user before Task 6)

**Files:**
- Modify: `derivation.md` (part 3 of spec section 7)

- [ ] **Step 1: Write part 3**: crossed strings with obstructions (Hottel): the strings are pulled tight inside the gas; why the rule still holds; a fully hidden pair gives 0 (all four strings pass the same corner and cancel; example gate1 -> gate2 in the step); row sums telescope to 1; reciprocity is built in; shortest paths bend only at reflex corners (so: straight if visible, else through reflex corners, Floyd–Warshall between them). Worked example: F(pump -> gate2) = 0.162570384968221 with the four strings from the "Test shapes" table, against 0.2071067811865475 unobstructed.

- [ ] **Step 2: Check the numbers** with a scratch script.
Expected: as in the table.

- [ ] **Step 3: Commit, then stop for the user's review**

```bash
git add derivation.md
git commit -m "Derivation: crossed strings with taut strings around corners"
```

---

### Task 6: View factors and gate factors on any polygon; run_model on a geometry

**Files:**
- Modify: `radiosity/visibility.py` (add taut strings), `radiosity/viewfactors.py`, `radiosity/gatesource.py` (`gate_view_factors`), `radiosity/solver.py` (`run_model`)
- Test: `tests/test_viewfactors.py`, `tests/test_gatesource.py`, `tests/test_solver.py`

**Interfaces:**
- Consumes: `visible_pieces`, `inside_polygon` (Task 4), `build_panels`, `box_geometry`, `load_geometry`.
- Produces:
  - `reflex_corners(panels, tol=1e-12) -> (R, 2)`: panel junctions where cross(t_in, t_out) < −tol.
  - `taut_distances(p, q, panels) -> (len(p), len(q))` [m]: shortest path inside the gas. p sees q when no panel properly crosses pq and the midpoints of the pieces of pq between the boundary points it touches are inside or on the boundary. With no reflex corners it returns exactly the `np.hypot` matrix of today's `_dist`.
  - `view_factor_matrix(panels)`: same formula with `taut_distances` in place of `_dist`.
  - `gate_view_factors(...)`: same signature; at every gate Gauss point the visible pieces (`normal=n_g`); keep `w @ M / L.sum()` with M the dense (gate points, N) matrix of the summed `|H(q_b) − H(q_a)|`, so the box stays bit-identical.
  - `run_model(mesh_size=0.01, zeta_pump=0.3, gates=None, T_wall=300.0, geometry=None)`: None = `box_geometry()`; result gets `"geometry"`.

- [ ] **Step 1: Write the failing tests**

```python
STEP_G = load_geometry(ROOT / "geometries/step.toml")
JT_G = load_geometry(ROOT / "geometries/jt60sa_subdivertor.toml")

def _block(p, F, a, b):           # L_a F(a -> b) summed over panels, / L_a
    i, j = p["segment"] == a, p["segment"] == b
    return (p["length"][i, None] * F[np.ix_(i, j)]).sum() / p["length"][i].sum()

def test_taut_distances_step():
    p = build_panels(STEP_G, 0.05)
    pts = np.array([[0, 0], [0.4, 0], [0.2, 0.4], [0, 0.4]], float)
    D = taut_distances(pts, pts, p)
    assert D[0, 2] == pytest.approx(np.sqrt(0.2), abs=1e-15)
    assert D[1, 3] == pytest.approx(np.sqrt(0.32), abs=1e-15)
    assert D[1, 2] == pytest.approx(np.sqrt(0.08) + 0.2, abs=1e-15)
    assert D[0, 3] == pytest.approx(0.4, abs=1e-15)

def test_taut_convex_is_hypot():
    p = build_box_panels(0.05)
    D = taut_distances(p["p0"], p["p1"], p)
    assert np.array_equal(D, np.hypot(*(p["p0"][:, None] - p["p1"][None]).transpose(2, 0, 1)))

@pytest.mark.parametrize("h", [0.05, 0.02])
def test_step_pump_to_gate2(h):
    p = build_panels(STEP_G, h); F = view_factor_matrix(p)
    assert _block(p, F, "pump", "gate2") == pytest.approx(0.162570384968221, abs=1e-12)
    assert abs(_block(p, F, "gate1", "gate2")) < 1e-14

@pytest.mark.parametrize("g", ["step", "jt60sa"])
def test_reciprocity_and_rows(g):   # id jt60sa = test_jt60sa_reciprocity_and_rows in Review Focus
    p = build_panels(STEP_G if g == "step" else JT_G, 0.02); F = view_factor_matrix(p)
    LF = p["length"][:, None] * F
    assert np.allclose(LF, LF.T, rtol=0, atol=1e-12 * LF.max())
    assert np.allclose(F.sum(axis=1), 1.0, rtol=0, atol=1e-12)
    assert F.min() >= -1e-14
```

- `test_view_factors_match_quadrature` (test-only helper `quadrature_F(panels, n_gauss)`: Gauss–Legendre along panel i of 0.5·|Δsin| over the visible pieces of panel j, the approach B of the spec): on the step at mesh 0.1, segment blocks agree within `rtol=1e-3` at n_gauss = 64, and the largest block error at 64 is smaller than at 16.
- `test_gate_factors_sum_to_one` (step and JT-60SA, mesh 0.05, default gates and a drift): `Ftilde.sum() == approx(1, abs=1e-12)` for every gate.
- `test_gate_at_rest_matches_view_factor` (step): gate2 at rest, n_gauss=64: Ftilde summed over pump panels within `rtol=1e-3` of 0.325140769936442.
- `test_conservation_on_polygons` (step and JT-60SA, mesh 0.02, zeta 0.3, default gates and a drifting gate1): `inflow == pumped + sum(leaving)` to `rel=1e-12`.

- [ ] **Step 2: Run to see them fail**

Run: `"$PY" -m pytest -q tests/test_viewfactors.py tests/test_gatesource.py tests/test_solver.py`
Expected: FAIL (`taut_distances` not defined, `run_model` has no `geometry`).

- [ ] **Step 3: Implement** `reflex_corners`, `taut_distances`, the `_dist` swap, the visible pieces in `gate_view_factors`, the `geometry` argument of `run_model` (uses `build_panels(geometry, mesh_size)`).

- [ ] **Step 4: Run the suite**

Run: `"$PY" -m pytest -q`
Expected: PASS, including `test_box_fluxes_bit_identical`.

- [ ] **Step 5: Commit**

```bash
git add radiosity tests
git commit -m "View factors by taut strings, gate factors over visible pieces, run_model on a geometry"
```

---

### Task 7: Moments over visible pieces

**Files:**
- Modify: `radiosity/moments.py` (`wall_moments`, `gate_moments`, `_sums`, `_inside`, `moments_on_mesh`, `cell_average`, module docstring)
- Test: `tests/test_moments.py`

**Interfaces:**
- Consumes: `visible_pieces`, `inside_polygon`, `cells_inside` (Task 4); `build_mesh` (Task 2); `run_model(..., geometry=)` and `result["geometry"]` (Task 6).
- Produces: `wall_moments(points, panels, J, T_wall, pieces=None)`, `gate_moments(points, panels, gates, n_gauss=64, pieces=None)` (None = compute `visible_pieces(points, panels)`); `_sums` computes the pieces once and passes them to both. In `gate_moments`, touching pieces of one gate are merged into runs and Gauss runs over each run (a fully visible gate is then exactly today's single range). `_inside`: `ValueError("points outside the gas: ...")`; boundary points moved `nudge` along the inward normal (at a corner the normalised sum of the two normals). `moments_on_mesh` uses `build_mesh(result["geometry"], result["mesh_size"])`. `cell_average`: cells with `cells_inside == False` are NaN in every output; no points evaluated there.

- [ ] **Step 1: Write the failing tests**

```python
@pytest.mark.parametrize("g", ["step", "jt60sa"])
def test_uniform_maxwellian(g):      # no pump, both gates at rest, 300 K, 1e19
    geo = load_geometry(ROOT / f"geometries/{'step' if g == 'step' else 'jt60sa_subdivertor'}.toml")
    r = run_model(0.02, 0.0, geometry=geo)
    pts = (np.array([[0.1, 0.1], [0.3, 0.1], [0.1, 0.35], [0.05, 0.3], [0.19, 0.21]])
           if g == "step" else geo["probe"][None, :] + np.array([[0, 0], [0.05, 0.05], [-0.03, 0.02]]))
    m = moments(pts, r)
    assert np.allclose(m["n"], 1e19, rtol=1e-6, atol=0)
    assert np.allclose(m["T"], 300.0, rtol=1e-8, atol=0)
    assert np.all(np.linalg.norm(m["u"], axis=1) < 1e-3)

@pytest.mark.parametrize("g", ["step", "jt60sa"])
def test_moments_on_mesh_finite(g): ...   # run_model(0.02, 0.3, DRIFT, geometry=...): all n, T, p, u finite, n > 0

def test_cut_conservation_step():
    r = run_model(0.05, 0.3, DRIFT, geometry=STEP_G)
    xq, wq = np.polynomial.legendre.leggauss(64)
    y = 0.1 * (1 + xq); m = moments(np.column_stack([np.full_like(y, 0.3), y]), r)
    through = 0.1 * wq @ m["nu"][:, 0]                 # rightward through x = 0.3, 0 < y < 0.2
    p = r["panels"]; right = (p["label"] == "pump") & (p["p0"][:, 0] >= 0.3 - 1e-12)
    pumped_right = (r["zeta"][right] * r["arriving"][right]).sum()
    assert through == pytest.approx(r["leaving"]["gate1"] - r["inflow"]["gate1"] + pumped_right, rel=1e-4)

```

- `test_points_outside_gas_raise`: (0.3, 0.3) in the step -> `ValueError` matching `outside the gas`.
- `test_reflex_corner_is_limit_from_inside`: moments at r = (0.2, 0.2) equal those at (0.2 − 1e-7, 0.2 − 1e-7) to `rel=1e-5` (the nudge goes along the bisector (−1, −1)/sqrt(2); at a reflex corner the limit depends on the direction of approach, so the test uses the same direction).
- `test_cell_average_step_nan_outside`: `cell_average(r, 4, 4)` on the step: the 4 cells with x > 0.2 and y > 0.2 NaN in n, u, T, p; the other 12 finite.

- [ ] **Step 2: Run to see them fail**

Run: `"$PY" -m pytest -q tests/test_moments.py`
Expected: FAIL (points in the upper arm see through the step: wrong n; mesh is the box).

- [ ] **Step 3: Implement** as in Interfaces.

- [ ] **Step 4: Run the suite**

Run: `"$PY" -m pytest -q`
Expected: PASS, including `test_box_moments_unchanged`.

- [ ] **Step 5: Commit**

```bash
git add radiosity/moments.py tests/test_moments.py
git commit -m "Moments over the visible pieces of each panel and gate"
```

---

### Task 8: Monte Carlo on any polygon

**Files:**
- Modify: `montecarlo/tpmc.py` (`_first_hit`, `_run_batch`, `run_tpmc` cells)
- Test: `tests/test_tpmc.py`, `tests/test_compare_moments.py`, `tests/test_compare.py`

**Interfaces:**
- Consumes: `first_hit`, `cells_inside` (Task 4); `run_model(..., geometry=)`.
- Produces: `_first_hit(pos, d, panels) -> s (m,)` arc coordinate `s0[i] + |hit - p0[i]|` (the panels are the polygon, so `run_tpmc` keeps its signature; W, H go away). Cells with `cells_inside == False` are NaN (value and error). `compare_case(..., geometry=None)`, `compare_moments(..., geometry=None)` in `compare.py` pass it to `run_model` and use `det["panels"]` as now.

- [ ] **Step 1: Write the failing tests**
  - `test_first_hit_arc_coordinate_step`: from (0.1, 0.1) along (1, 0): s = 0.4 + 0.1; from (0.1, 0.35) along (1, −1)/sqrt(2): s at (0.2, 0.25) on the vertical step edge = 0.4 + 0.2 + 0.2 + 0.05.
  - `test_every_particle_ends_step`, `test_no_pump_everything_leaves_step` (as the box versions, geometry step, 2000 particles).
  - `test_cells_no_pump_uniform_step`: no pump, gates at rest, grid (4, 4): the 4 outside cells NaN; inside cells n within 5 sigma of 1e19.
  - slow `test_fractions_match_tpmc_step` and slow `test_fractions_match_tpmc_jt60sa`: `compare_case(0.02, 0.3, DRIFT, 200_000, 1, geometry=...)`: pumped and leaving fractions within 3 sigma.
  - slow `test_cell_moments_match_tpmc_step` (grid 4) and slow `test_cell_moments_match_tpmc_jt60sa` (grid 30): `_assert_agree` on the finite cells only.

- [ ] **Step 2: Run to see them fail**

Run: `"$PY" -m pytest -q tests/test_tpmc.py`
Expected: FAIL (`_first_hit` takes W, H).

- [ ] **Step 3: Implement.** Make `_assert_agree` skip NaN cells (`np.isfinite`) — the box has none, so its existing tests are unchanged.

- [ ] **Step 4: Run fast suite, then the slow tests**

Run: `"$PY" -m pytest -q` then `"$PY" -m pytest -q -m slow`
Expected: PASS both, including `test_box_monte_carlo_unchanged`.

- [ ] **Step 5: Commit**

```bash
git add montecarlo/tpmc.py compare.py tests
git commit -m "Monte Carlo flights and cell tallies on any polygon"
```

---

### Task 9: Input file and run.py

**Files:**
- Modify: `run.py` (`SCHEMA`, `load_case`, `_check_value` for T_wall, `describe`, `mesh_figure`, `run_case`; remove `CENTRE`, `WALLS`, `GATES`, `build_box_mesh` import), `case.toml` (geometry line as a comment; correct the `grid` comment)
- Create: `case_jt60sa.toml` (geometry JT-60SA, T_wall 812.0, grid 30, both gates n 1e19, T 812, V 0)
- Test: `tests/test_run.py`

**Interfaces:**
- Consumes: `load_geometry`, `box_geometry`, `segment_names` (Task 1); `build_mesh` (Task 2); `run_model(..., geometry=)`, `compare_*` / `run_tpmc` unchanged signatures.
- Produces: `[model] geometry = "<path>"` optional (relative to the case file; omitted = box). Case dict gains `"geometry"` (the dict). `T_wall` table keys = `segment_names(geometry, "wall", "pump")`; gate sections = `segment_names(geometry, "gate")`. Errors: `model.geometry: must be a path (text), got ...`, `model.geometry: file not found: <path>`, `model.geometry: <load_geometry message>`. Probe line: `probe (x, y): n ... m^-3, u (...) m/s, T ... K, p ... Pa` (x, y in m, `.4g`); no probe = no line. `describe` starts with `geometry <title>`.

- [ ] **Step 1: Write the failing tests and make the four allowed edits** (Global Constraints)
  - `test_geometry_omitted_is_box`, `test_geometry_relative_to_case_file` (case in `tmp_path`, geometry copied next to it).
  - `test_jt60sa_case_loads`: `load_case(ROOT / "case_jt60sa.toml")`; T_wall table with the four JT-60SA names loads; with `left = 300.0` added: error `model.T_wall.left: unknown key`.
  - `test_gate_sections_follow_geometry`: a step-shape case without `[gate2]` -> `gate2: missing`.
  - `test_bad_geometry_in_case`: missing file and a clockwise file -> `model.geometry: ...`.
  - `test_probe_printed` / edited tests: `"probe (0.25, 0.25)"` in the output for the box.
  - `test_walls_match_box` (rewritten): `load_case(REFERENCE)` with a T_wall table over `segment_names(box_geometry(), "wall", "pump")` loads, and that list is `["pump", "right", "top", "left"]`.
  - All existing T_wall error tests keep their messages word for word.

- [ ] **Step 2: Run to see them fail**

Run: `"$PY" -m pytest -q tests/test_run.py`
Expected: FAIL (new tests; edited tests until run.py changes).

- [ ] **Step 3: Implement**: read `raw["model"].get("geometry")` first, load the geometry, then build the gate part of the schema and check T_wall against the geometry's names (same message formats as today).

- [ ] **Step 4: Run the suite**

Run: `"$PY" -m pytest -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add run.py case.toml case_jt60sa.toml tests/test_run.py
git commit -m "Input file: geometry key; walls, gates and probe come from the geometry"
```

---

### Task 10: Plots and standalone scripts

**Files:**
- Modify: `show_results.py` (`plot_box_map` -> `plot_boundary_map`, `plot_side` -> `plot_segment`, `plot_results`, `case_parser`, `gates_from_args`), `show_moments.py` (`draw_box` -> `draw_outline`, arrows, `__main__`), `show_mesh.py` (argparse with `--geometry`), `compare.py` (`main`), `run.py` (`mesh_figure(mesh_size, geometry)`)
- Test: `tests/test_plots.py`

**Interfaces:**
- Consumes: `result["geometry"]`, `segment_names`, `inside_polygon`.
- Produces: `plot_results(r, mc=None)`: two boundary maps (Phi, J) on the left, one plot per segment (Phi and J against arc length from the segment's first point; MC points as today), segment names at segment midpoints just outside the boundary, limits from the bounding box. `plot_moments(r, m, n_arrows=10)`: polygon outline, arrows on an n_arrows x n_arrows grid over the bounding box at inside points only. `case_parser` gains `--geometry` (default: box); `gates_from_args(a, geometry)` puts the Maxwellian on every gate of the geometry.

- [ ] **Step 1: Write the failing tests**
  - `test_plot_results_one_axis_per_segment` (step: 5 segment axes + 2 maps; JT-60SA: 6 + 2), with and without an MC result.
  - `test_plot_moments_polygon` (step): figure made; every arrow position inside the gas.
  - `test_scripts_accept_geometry`: `case_parser().parse_args(["--geometry", "geometries/step.toml"])` and `gates_from_args` gives `{"gate1", "gate2"}`.

- [ ] **Step 2: Run to see them fail**

Run: `"$PY" -m pytest -q tests/test_plots.py`
Expected: FAIL.

- [ ] **Step 3: Implement.**

- [ ] **Step 4: Run the suite and the JT-60SA case end to end**

Run: `"$PY" -m pytest -q`, then `"$PY" run.py case_jt60sa.toml` with `save = 1` in a copy, and look at every saved figure.
Expected: PASS; the figures show the JT-60SA outline, the pump pocket filled with gas, no empty or mislabelled panels.

- [ ] **Step 5: Commit**

```bash
git add show_results.py show_moments.py show_mesh.py compare.py run.py tests/test_plots.py
git commit -m "Plots and scripts for any geometry"
```
