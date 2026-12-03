# Design: density, flow, temperature and pressure in the 2D box (moments step)

Date: 2026-12-03. Physics: `derivation.md`, section "Moments in 2D" (items 1-7 below).
Builds on version 1 (`2026-12-03-radiosity-box-design.md`). Items marked
**[builder call]** were not decided by the user and may be changed.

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
  - `moments(points, result, T_wall=300.0)` -> dict `n [m^-3], nu [m^-2 s^-1],
    u [m/s], M [kg m^-1 s^-2], P [Pa], T [K], p [Pa]`.
  - `moments_on_mesh(result, T_wall=300.0)` -> the same dict on the interior mesh nodes,
    plus `nodes`, `triangles`. Boundary nodes are moved 1e-9 m toward the box centre
    (limit from inside) **[builder call]**.
  - `cell_average(result, nx=10, ny=10, n_q=4, T_wall=300.0)`: n, n u, M averaged over
    each cell with n_q x n_q Gauss points, then u, T, p from the averages (the same
    order as the TPMC).
- `tpmc.run_tpmc(..., grid=None, T_wall=300.0)`: with `grid=(nx, ny)` it also returns
  `"cells"`: dict with `n, u (C,3), T, p` and their `_err` (batch errors of the
  per-batch derived values), plus `x_edges, y_edges`. Cells never visited give NaN for
  u, T (n = 0).
- `show_moments.py`, `compare.py --moments`: as in section 2.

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
- TPMC: chord lengths of a flight sum to its length; no-pump case gives n = n_g and
  T = 300 K per cell within 4 sigma; reproducible; few particles: no crash.
- Slow: per cell, (det - MC)/sigma for n, T, u_x, u_y: rms < 1.3 and max < 5, for rest
  and drift (mesh 0.01, 200 000 particles).

## 6. Left to the builder
Gauss orders, the boundary-node offset, chord vectorisation details, plot styling, and
all items marked [builder call].
