# Design: density, flow, temperature and pressure in the 2D box (moments step)

Date: 2026-12-03. Physics: `derivation.md`, section "Moments in 2D" (items 1-7 below).
Builds on version 1 (`2026-12-03-radiosity-box-design.md`). Items marked
**[builder call]** were not decided by the user and may be changed.
Status: implemented on branch moments-v1 and merged into master (2026-12-03). Updated
after implementation and the final review to match the code; changes are marked
*(as built)*. Since 2026-12-04 the modules live in `radiosity/` (mesh, moments, ...)
and `montecarlo/` (tpmc); the scripts stay at the top level (see the v1 spec, section 7).

## 1. Intent

Add the gas state inside the box to the deterministic model: density n, flow velocity u,
kinetic temperature T and pressure p = n k T, so the model can later be compared with
sub-divertor measurements. As before, an independent test-particle Monte Carlo (TPMC)
checks the result, and the user steers one module at a time (tests first, stop after
each task).

### Goals
- 2D triangle mesh of the interior (gmsh), conforming to the boundary panels.
- Moments at any set of points: n, n u (3D), momentum flux tensor M (3x3), u, P, T, p.
- Moments on the interior mesh nodes, and averaged over the cells of a square grid.
- TPMC: per-cell n, u, T, p from a track-length estimator, with batch error bars.
- `show_moments.py` (maps) and `compare.py --moments` (deterministic vs TPMC per cell).

### Non-goals
- Gauge model (what a sub-divertor gauge reads): later, noted in `derivation.md`.
- Non-uniform wall temperature, collisions, non-convex geometry.

### Anti-goals
- Changing the flux model of version 1 (its results must not change).
- A TPMC that uses the deterministic moment formulas.

## 2. Decisions (user)
- p = n k T with T the kinetic temperature (p = tr(P)/3).
- All walls and the pump at one uniform T_w = 300 K (parameter `T_wall`, default 300 K).
- Interior mesh size = panel mesh size (one `mesh_size`).
- TPMC tallies on a square grid of cells, default 10 x 10 cells of 5 cm; the
  deterministic moments are averaged over each cell for the comparison.
- Plots: four maps (n, p, T, flow speed with arrows) on the triangle mesh; comparison as
  per-cell scatter plots deterministic vs MC (n, T, p, u_y) with error bars and y = x.

## 3. Approach

One sensible way (approved with the formulas): closed-form per-panel sums for walls and
pump (derivation item 3) and a Gauss-Legendre angle integral per gate (item 4),
vectorised over points x panels. Alternatives considered and dropped: evaluating on a
regular grid instead of the gmsh nodes (user chose the gmsh mesh); a full numerical
angle integral for the walls too (slower and less accurate than the exact panel sums).

TPMC density estimator: for every flight, the exact chord length in each grid cell it
crosses, divided by the in-plane speed w, is the time spent there **[builder call:
exact chords rather than random points along the flight; lower noise, still
vectorisable]**. Per cell accumulate sum(tau), sum(tau v), sum(tau v v) with the full 3D
velocity (v_z included); then n = (Gamma_total / N) sum(tau) / A_cell, n u and M likewise.
This needs the sampled speeds and v_z for the first time (so far only directions were
used). Wall re-emission uses T_wall.

## 4. Interfaces (new or changed)

- `mesh.build_box_mesh(mesh_size=0.01, ...)` -> `(panels, nodes (M,2) [m],
  triangles (K,3) int, on_boundary (M,) bool)`; panels identical to `build_box_panels`.
- `solver.run_model` additionally returns `"gates"` (the completed gate input) and
  `"mesh_size"`; flux results unchanged.
- `moments.py` (new):
  - `direction_kernels(e, comp)`: the item-2 moment densities per radian for unit
    in-plane directions e (Q,2) and one Maxwellian component.
  - `wall_moments(points, panels, J, T_wall)`, `gate_moments(points, panels, gates,
    n_gauss=64)` -> `(n (M,), nu (M,3), Mom (M,3,3))` in SI units.
  - `moments(points, result, T_wall=300.0, n_gauss=64)` -> dict `n [m^-3],
    nu [m^-2 s^-1], u [m/s], M [kg m^-1 s^-2], P [Pa], T [K], p [Pa]`.
    *(as built, final review)* Points on the box sides (within 1e-12 m) are moved 1e-9 m
    toward the box centre before evaluation, so a boundary value is the limit from
    inside (derivation item 7) **[builder call]**; exactly on a panel line the angle
    range is ambiguous and gave wrong values before this fix. Points outside the box
    raise `ValueError`. `wall_moments` and `gate_moments` themselves are for interior
    points only.
  - `moments_on_mesh(result, T_wall=300.0)` -> the same dict on the interior mesh nodes,
    plus `nodes`, `triangles` (boundary nodes handled by `moments`).
  - `cell_average(result, nx=10, ny=10, n_q=4, T_wall=300.0)`: n, n u, M averaged over
    each cell with n_q x n_q Gauss points, then u, T, p from the averages (the same
    order as the TPMC).
- `tpmc.run_tpmc(..., grid=None, T_wall=300.0)`: with `grid=(nx, ny)` it also returns
  `"cells"`: dict with `n, u (C,3), T, p` and their `_err` (batch errors of the
  per-batch derived values), plus `x_edges, y_edges`. Cells never visited give NaN for
  u, T (n = 0). *(as built)* Such cells give p = 0; u, T, p are averaged over the
  batches that visited the cell. Grid edges come from the panel extent.
  `tpmc.chords(pos, end, x_edges, y_edges) -> (flight, cell, length)` splits flights
  at the grid lines. The flux tallies are unchanged: the velocities (incl. v_z) were
  already sampled, so the random stream is the same.
- `show_moments.py`, `compare.py --moments`: as in section 2. *(as built)*
  `show_moments.py` prints n, u, T, p at the box centre; T is coloured on a diverging
  scale centred on T_w = 300 K; flow arrows at the 10 x 10 cell centres.
  `compare.compare_moments(mesh_size, zeta_pump, gates, n_particles, seed, nx=10,
  ny=10) -> (det_cells, mc_cells)`; `compare.py --moments [--cells 10]` prints rms and
  max of (det - MC)/sigma for n, T, p, u_x, u_y and replaces the flux comparison in
  that run (without `--moments` the flux comparison is unchanged) **[builder call]**.

## 5. Tests (written first)
- Mesh: triangle areas sum to 0.25 m^2; boundary nodes are exactly the panel end points;
  panels identical to `build_box_panels`.
- Kernels: `direction_kernels` vs brute-force (w, v_z) integration, rtol 1e-8.
- Closed box (all panels walls, uniform J, 300 K): n = 4 J / vbar, u = 0, P isotropic,
  T = 300 K (rtol 1e-10).
- Gate at rest = wall panel with J = n vbar / 4 (rtol 1e-8).
- V_z changes u_z and the z-parts of M, not n.
- Gate without inflow contributes nothing (no NaN).
- No pump, gates at rest at T_w: n = n_g, T = 300 K, |u| small everywhere (mesh 0.02).
- Particle conservation: net downward flux through y = 0.1, 0.25, 0.4 m equals the
  pumped rate within 1e-3 (mesh 0.02), for rest and drift.
- Boundary nodes and corners: finite moments, n > 0.
- *(as built, final review)* Points exactly on the boundary (walls, gates, pump, all
  corners): no-pump case gives n = n_g, T = 300 K, u = 0; with a strong drift
  (V = (0, -2000, 0) m/s) a boundary point equals a point 1e-7 m inside; points outside
  the box raise.
- TPMC: chord lengths of a flight sum to its length (incl. flights starting on a grid
  line or the boundary); one known flight gives the expected cells and lengths;
  no-pump case gives n = n_g, T = 300 K and p = n_g k 300 K per cell within 4 sigma
  (24 of 25 cells); reproducible, flux results identical with and without grid; few
  particles (*(as built)* 8, so that some cells stay empty): no crash, empty cells
  n = 0, u and T NaN.
- Slow: per cell, (det - MC)/sigma for n, T, u_x, u_y: rms < 1.3 and max < 5, for rest
  and drift (mesh 0.01, 200 000 particles). *(as built)* Plus a fast check that both
  models use the same grid.

## 6. Left to the builder
Gauss orders, the boundary-node offset, chord vectorisation details, plot styling, and
all items marked [builder call].

## 7. Results as built (mesh 0.01 m, zeta 0.3, gates n = 1e19 m^-3, T = 300 K)

| case | n at centre [m^-3] | u at centre [m/s] | T [K] | p [Pa] |
|---|---|---|---|---|
| rest | 6.70e18 | (0, -106, 0) | 298.2 | 0.0276 |
| drift V = (600, -600, 300) m/s | 1.44e19 | (17.5, -118.6, 47) | 324.1 | 0.0642 |

In the rest case T is below 300 K by m u^2 / (3k): T excludes the energy of the mean
flow. TPMC vs deterministic per cell (10 x 10 cells, 200 000 particles), rms / max of
(det - MC)/sigma:

| case | n | T | p | u_x | u_y |
|---|---|---|---|---|---|
| rest | 1.07 / 3.0 | 1.00 / 2.8 | 1.07 / 2.6 | 1.08 / 3.3 | 1.11 / 3.0 |
| drift | 0.96 / 3.3 | 1.08 / 3.6 | 0.88 / 2.6 | 0.96 / 3.2 | 0.97 / 2.7 |

## 8. Known limitations (from the final review, not fixed)
- TPMC u, T, p are derived per batch and then averaged (section 4), which biases them
  at low particle counts: T about 1.4 % low at 2 000 particles, 8 % at 400, negligible
  at the default 200 000. Deriving them from the sums over all batches would remove
  this.
- Where n = 0 (no inflow at all), the deterministic model gives p = NaN, although the
  `_derive` docstring says p = 0; the TPMC gives p = 0.
- `moments_on_mesh` has no `n_gauss` option and `cell_average` uses 64 Gauss points;
  64 is ample up to about 10 thermal speeds of normal drift (3e-7 relative there).
- `compare.py --moments` prints inf for rms/max when a cell was never visited in any
  batch (n_err = 0; only with very few particles).
- `show_moments.py` draws the box assuming 0.5 m sides; `moments_on_mesh` rebuilds the
  mesh with the default geometry. Both are consistent while `run_model` has no
  geometry parameters.
- At points where J jumps (pump/wall corners, gate edges) the boundary value depends
  on the direction of approach (derivation item 7); "toward the centre" is used.
- `run_tpmc` with fewer particles than batches returns NaN without an error (v1).

Superseded 2026-12-08: T_wall is stored in the run_model result; moments, cell_average and plot_moments read it there (docs/plans/2026-12-08-t-wall-in-result.md).
