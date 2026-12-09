# Arbitrary (polygon) geometry — design

Status: proposed 2026-12-09 (user's note 2).

## Why

The main goal of the model is a comparison with SOLPS-ITER (EIRENE) for the JT-60SA
sub-divertor. That needs the real sub-divertor shape instead of the 0.5 m x 0.5 m box.
The shape is not convex: the dome and the pocket behind the pump hide parts of the wall
from each other. Today every part of the code assumes that every panel sees every other
panel in full.

The user went through the box code line by line and understands it. This change must
**extend** that code, not rewrite it, and every new step must be written out so the user
can follow it the same way (with real numbers on a small example).

## Goals

- Any closed, simple polygon given in a geometry file, with named boundary segments
  that are wall, pump or gate. First real use: the JT-60SA sub-divertor.
- Exact handling of shadowing (visibility) in all four places that look through the gas:
  wall-wall view factors, gate view factors, moments at interior points, and the
  Monte Carlo (TPMC) flights.
- The box is one geometry among others; its results do not change.
- New derivations written into `derivation.md` before the code that uses them, each with
  a worked example on a small hand-checkable shape.

## Non-goals

- Toroidal geometry: stays a flat slab, extruded in z (decided by the user).
- Domains with islands (a wall floating inside the gas). The dome is part of the boundary.
- Curved boundaries (polygons only), bent gates.
- Gate input as fluxes or profiles (note 5), temperature profiles along a segment.
- Matching EIRENE's pump. EIRENE's pump surface (input.dat surface 103) is one-sided:
  transparent from one side, from the other side reflecting 95 % for D2
  (RECYCT 0.95, TRANSP1 0), and it does not close the pocket mouth (gaps of ~10 mm at
  both ends). This model's pump is v46-v47 at the bottom of the pocket, with one zeta.
  The zeta that matches SOLPS is an open point for the comparison, not part of this work.
- The transitional regime of the DIVGAS case in the JT-60SA paper (this model is free
  molecular).
- Averages over EIRENE's triangles.

## Anti-goals (a failure even if it runs)

- A rewrite of the box code paths the user already understands. New ideas live in new,
  clearly named functions; existing functions change only where the box assumption sits.
- Any change in the box results: fluxes (F, J, Phi, pumped and leaving fractions)
  bit-identical; moments equal to round-off; all existing tests pass unchanged.
- A formula in the code that is not in `derivation.md`.
- A malformed geometry file (open, clockwise, self-crossing, unknown role, bent gate)
  accepted silently.
- Wall names ("left", "top", ...) or box sizes (0.25, 0.5) left in code that now has to
  work for any geometry.

## Approaches considered (chosen: A)

How to find what is visible:

- **A (chosen by the user): exact.** Wall-wall view factors by crossed strings with
  *taut strings* (shortest paths inside the gas, bending around inward corners);
  everything else by exact *visible angular pieces* from a point. Reciprocity and row
  sums stay exact; for a convex shape the strings are straight, so the box is unchanged.
- **B: visible pieces for everything,** including wall-wall view factors as Gauss-Legendre
  along panel i of (1/2) delta-sin over the visible pieces of panel j. Row sums still 1,
  but reciprocity and each single F_ij only up to quadrature error (kinks at shadow
  edges). One idea fewer to learn. B is kept as an independent **test** of A.
- **C: unobstructed factors times a sampled visible fraction.** Approximate everywhere,
  slow at shadow edges. Rejected.

## Design

### 1. Geometry file

One TOML file per shape, in a new folder `geometries/`. Format (decided with the user):

```toml
title = "JT-60SA sub-divertor, from SOLPS jt60sav6_03122020.ogr"
unit  = "mm"          # "mm" or "m"; converted to m on reading. x = R, y = Z.
probe = [2300, -2850] # optional: point where run.py prints the moments

# Closed boundary, counter-clockwise (gas on the left). A segment starts at its first
# point and runs through its points to the first point of the next segment; the last
# segment runs to the first point of the first segment.
[[segment]]
name = "inner_wall"
role = "wall"
points = [[1922, -2480], [2057, -2505], ...]
```

- `role` is `wall`, `pump` or `gate`. A gate's name must start with `gate`.
- `points`: the segment's corner points in order; a segment with one point is one edge.
- A gate is exactly one straight edge (one point): the gate source uses one normal per gate.
- Several pump segments are allowed; they all get the same zeta.

**Checks on reading** (each a `ValueError` naming the file and the problem): unknown
keys or roles, unit not mm/m, fewer than 3 edges, zero-length edge, gate with more than
one edge or a name not starting with `gate`, duplicate segment names, edges that cross
or touch other than at their shared corner, clockwise orientation (signed area <= 0),
probe not inside the gas.

**Files:**
- `geometries/box.toml`: today's box (pump bottom, right, gate2 0.5->0.35, top, gate1
  0.15->0, left; starting at the origin), so the panels come out in today's order.
- `geometries/jt60sa_subdivertor.toml`: the agreed domain, in mm, counter-clockwise:
  `inner_wall` v36..v45, `pump` v46->v47, `outer_wall` v47..v56, `gate1` v57->d3,
  `dome` d3, d4, d5, d6, `gate2` d0->v36 (coordinates from jt60sav6_03122020.ogr; signed
  area +0.121 m^2, perimeter 2.26 m, shortest edge 20.5 mm). The vertex names go in
  comments, for tracing back to the .ogr file.
- `geometries/step.toml`: a small test shape with one inward corner (an L-shape), used
  for the worked examples in `derivation.md` and for the tests. The exact sizes are the
  builder's call; pick them so the hand calculations have round numbers.

### 2. Reading and meshing

- New module `radiosity/geometry.py`: `load_geometry(path) -> dict` with title, the
  segments (name, role, points in m), the closed list of corners with the segment name
  of each edge, and probe (or None). `box_geometry(width, height, gate1, gate2)` builds
  the same dict for the box.
- `radiosity/mesh.py`: the gmsh part of `_mesh_box` (corners + one named line per edge,
  physical groups per segment, read back the line elements, optional interior mesh)
  becomes `_mesh_polygon(geometry, mesh_size, interior)`. `build_box_panels` and
  `build_box_mesh` keep their signatures and call it with `box_geometry(...)`. New
  `build_panels(geometry, mesh_size)` and `build_mesh(geometry, mesh_size)`.
- Labels from roles: pump -> "pump", gate -> its name, wall -> "wall"; `segment` = name.
- Panel orientation and order come from the polygon itself: each panel runs in the
  direction of its edge (counter-clockwise), panels ordered by arc length from the first
  corner. This replaces `_arc_position` and the flip toward the box centre. `s0`, `s1`
  as now (arc length along the whole boundary).

### 3. Visibility (new module `radiosity/visibility.py`)

Two exact tools, each derived in `derivation.md` first.

**Visible pieces from a point.** For points x (M, 2) inside the gas, or on a gate:
for every panel, its *visible pieces*: the parts [q_a, q_b] of the panel (end points
on the panel) that are the *first* thing seen from x. Directions where what is seen
first can change are the directions to panel end points (these include all polygon
corners); between two such directions one ray at the middle direction, intersected with
the polygon edges, tells which panel is seen there. The pieces of all panels together
cover all directions exactly once (from a boundary point: the inward half-plane exactly
once). A panel can have more than one piece (an obstacle in front of its middle), or none.

*Why sub-segments and not angles (builder's call, 2026-12-09):* every existing formula
takes a panel's two end points and turns them into angles seen from x
(`_angle_range`, `H_towards`). With pieces stored as sub-segments the same expressions
run unchanged with q_a, q_b in place of p0, p1: "use the part of the panel you can see
instead of the whole panel". For a convex shape every piece is the whole panel,
q_a = p0 and q_b = p1 exactly, so the box goes through the new code and still gives
bit-identical numbers. One code path, no convex fast path.

**Taut-string distance between panel end points.** Length of the shortest path inside
the gas. A straight segment if it stays inside (touching the boundary or running along
it counts as inside), otherwise a path that bends only at inward (reflex) corners:
shortest paths between the reflex corners once (Floyd-Warshall or Dijkstra on their
visibility graph), then for end points p, q: min over reflex corners r, s visible from
p and q of |pr| + D(r, s) + |sq|. For a convex shape there are no reflex corners and
the distance is exactly today's `np.hypot`.

### 4. Where it is used (small changes in existing functions)

- `viewfactors.view_factor_matrix`: same crossed-string formula; `_dist` replaced by the
  taut-string distance. Box: bit-identical.
- `gatesource.gate_view_factors`: same Gauss-Legendre along the gate; at each gate point
  the sum of |H(alpha(q_b)) - H(alpha(q_a))| over the *visible pieces* of panel i instead
  of over its two end points. The sum over all panels stays exactly 1 at every gate point.
- `moments.wall_moments`: same closed form per piece (it only depends on the angle
  limits f1, f2 from `_angle_range(x, q_a, q_b)`), summed over the visible pieces of each
  panel.
- `moments.gate_moments`: same Gauss-Legendre in phi, over each visible piece of the gate.
- Box: all of these give bit-identical results through the new code (see section 3).
- `moments._inside`: point-in-polygon test; points on the boundary moved by `nudge`
  along the inward normal (at a corner: the mean of the two normals). Error for points
  outside the gas.
- `moments.moments_on_mesh`: interior mesh of the run's geometry.
- `moments.cell_average`: grid x grid cells over the bounding box; cells not fully inside
  the gas are NaN (no Gauss points evaluated there). Decided by the user 2026-12-09:
  full cells only, no cut cells; on JT-60SA use a finer grid (30-40; at grid 10 only
  13 of 100 cells are fully inside, at 20 80, at 40 414). TPMC is a temporary check;
  averages for the SOLPS comparison (EIRENE triangles) are a later step.
- `solver.run_model(..., geometry=None)`: None = the box. The result carries the geometry.

### 5. Monte Carlo (`montecarlo/tpmc.py`)

- `_first_hit(pos, d, W, H)` -> `_first_hit(pos, d, geometry)`: smallest positive
  distance to any polygon edge, the edge the particle starts on excluded; returns the
  arc coordinate s as now, so the panel lookup by `s0` stays unchanged.
- Particles start on gates as now (a gate is one straight edge).
- Cell tallies on the same square grid as `cell_average`; cells not fully inside the gas
  are NaN. `chords` unchanged.

### 6. Input file and scripts

- `case.toml`: `[model] geometry = "geometries/jt60sa_subdivertor.toml"` (path relative
  to the case file); omitted = the box. `T_wall` table keys = the wall and pump segment
  names of the geometry; the gate sections must be exactly the geometry's gates. The
  hard-coded `WALLS` and `GATES` in `run.py` go; error messages name the geometry's
  segments.
- `CENTRE` in `run.py` -> the geometry's `probe`; no probe = no centre print.
  `geometries/box.toml` has `probe = [0.25, 0.25]`; the line is printed as
  `probe (x, y): n ..., u ..., T ..., p ...`.
- `load_case` reads the geometry first, then checks `T_wall` and the gate sections
  against it. For the box the error messages stay word for word
  (e.g. `model.T_wall.left: missing`).
- `grid` keeps its meaning: the bounding box cut into grid x grid cells (rectangular
  when the bounding box is not square); the case.toml comment is corrected.
- `show_results.py`: the boundary map draws the polygon; the per-side plots become one
  plot per segment of Phi and J against arc length along the segment.
- `show_moments.py`, `show_mesh.py`: polygon outline, segment names placed at the segment
  midpoints just outside the boundary, limits from the bounding box, arrows on a grid over
  the bounding box at points inside the gas. Equal aspect.
- `compare.py`: `geometry` argument passed through to `run_model` and `run_tpmc`.
- The standalone scripts' command lines get `--geometry` (default: the box).

### 7. Derivations (written before the code, reviewed by the user)

New section in `derivation.md`, "Arbitrary polygon geometry", with the step shape
(`geometries/step.toml`) as worked example with real numbers in each part:

1. What changes and what not: the kernel, the emission laws and the moment integrals are
   unchanged; only "which panel does direction phi from x hit first" changes.
2. Visible pieces from a point (why the critical directions are the end points; why one
   middle ray per interval is enough; why the pieces cover all directions once).
3. Crossed strings with taut strings: why the rule still holds with obstructions
   (Hottel), the fully hidden panel giving 0 exactly, row sums telescoping to 1,
   reciprocity; why shortest paths bend only at reflex corners.
4. Gate view factors and moments over visible pieces; why the gate factors still sum to 1.
5. Monte Carlo first hit on a polygon.

The "2D (extruded) box" section keeps its text; a pointer says the crossed-string rule there
is the convex special case.

### 8. Checks (tests)

- Box: every existing test passes unchanged, except tests of what this design removes:
  `test_walls_match_box` (checks the hard-coded `run.WALLS`; rewritten to check that the
  `T_wall` keys come from the box geometry) and the "box centre" text in
  `test_results_and_moments` and `test_save_writes_folder` (now "probe"). Builder's call,
  2026-12-09. F, J, Phi and fractions from
  `build_box_panels` vs `build_panels(load_geometry("geometries/box.toml"))` bit-identical.
- Geometry reading: one test per check in section 1.
- Visibility: on the step shape, pieces equal the hand values from `derivation.md`; pieces
  cover 2 pi (inside) or pi (on a gate); convex shape -> `_angle_range`.
- Taut strings: hand values on the step shape; convex -> `hypot`.
- View factors on the step shape: reciprocity and row sums to 1e-12; a fully hidden pair
  gives 0; each F_ij agrees with approach B (Gauss-Legendre over visible pieces) as that
  converges.
- Deterministic vs TPMC on the step shape and on JT-60SA: pumped and leaving fractions and
  panel fluxes within the MC error bars; cell moments as in today's slow comparison test
  (on JT-60SA with grid 30 or finer, full cells only).
- Conservation on JT-60SA: inflow = pumped + leaving to round-off.

## Left to the builder

- Data layout of the visible pieces (e.g. flat arrays point, panel, phi_a, phi_b) and
  chunking over points to bound memory.
- Tolerances for "on the boundary", "touching a corner", and rays through a corner
  (ties there do not change lengths or angles, so any consistent rule is fine).
- Sizes of the step shape; the probe point of the JT-60SA file (any point inside, e.g.
  in the middle of the pump pocket mouth).
- The order of tasks, as long as each derivation part is written and shown to the user
  before the code that uses it, and the box regression check comes first.
