# Wall temperature per segment Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Each wall segment and the pump get their own constant temperature from the input, used by both the deterministic moments and the Monte Carlo.

**Architecture:** Panels get a `segment` name next to their `label`; only the box builder knows the names (`pump`, `right`, `top`, `left`, `gate1`, `gate2`). One new module, `radiosity/walls.py`, turns `T_wall` (a number or a dict segment -> K) into one temperature per panel; `run_model` and `run_tpmc` both call it. The moments use the per-panel temperatures in the closed form that is already per panel.

**Tech Stack:** Python 3.13 (WinPython), numpy, gmsh, pytest. `PY="/c/Workdir/Programs/WinPython 3.13/WPy64-313130/python/python.exe"` (Git Bash; quote it).

**Spec:** docs/specs/2026-12-08-wall-temperature-per-segment-design.md

## Global Constraints

- `T_wall` is one number (all walls and the pump) or a dict with exactly one entry per non-gate segment; nothing else.
- A missing segment, an unknown segment (a gate name included) or a temperature that is not finite and > 0 is an error that names T_wall and the segment. Never a silent default.
- J, Y, emitted, arriving, pumped, leaving and all fractions do not depend on T_wall: bit-identical for any T_wall.
- One number T_wall keeps working everywhere: `run_model`, `run_tpmc`, `compare_case`, `compare_moments`, `--T_wall`, `case.toml`. `--T_wall` stays a single number.
- The Monte Carlo takes T_wall from the input, never from the deterministic result.
- The names `left`, `right`, `top` appear only in `radiosity/mesh.py` (box builder), `run.py` (`WALLS`), `case.toml`, tests and docs: never in `solver.py`, `moments.py`, `walls.py` or `tpmc.py`.
- Gate panels get temperature NaN; it must never reach a moment or a re-emitted particle.
- Comments few and short (user preference).

## Review Focus

1. Gates placed so the top wall has two pieces, or none (`gate1=(0.0, 0.25), gate2=(0.25, 0.5)`): two pieces share `top`; with none, `top` is not a segment and a table naming it is an unknown-segment error. Tests in Task 1 and Task 2.
2. NaN on gate panels leaking into the moments or the Monte Carlo: moments on the mesh with mixed temperatures are finite everywhere; MC cells too. Tests in Task 2 and Task 3.
3. A panel dict without `segment` (hand-built, older code): the panel's `label` serves as its segment. Test in Task 2.
4. Temperatures given as ints (`{"pump": 77, ...}`) or numpy floats are accepted and stored as float. Test in Task 2.
5. A uniform table (`{all: 450}`) gives exactly the same moments and MC tallies as `T_wall = 450`. Tests in Task 2 and Task 3.

---

### Task 1: Panels carry their segment name

**Files:**
- Modify: `radiosity/mesh.py` (module docstring, `panels_from_segments`, `_mesh_box`)
- Test: `tests/test_mesh.py`

**Interfaces:**
- Produces: `panels["segment"]` (N,) str array. `panels_from_segments(p0, p1, label, segment=None)`; `segment=None` means a copy of `label`. Box names: `"pump"` (bottom), `"right"`, `"top"` (every wall piece on the top side), `"left"`, `"gate1"`, `"gate2"`. `label` is unchanged: `"pump"`, `"gate1"`, `"gate2"`, else `"wall"`.

- [ ] **Step 1: Write the failing tests** (in `tests/test_mesh.py`)

```python
def test_segments_in_right_place():
    p = build_box_panels(0.05)
    seg, a, b = p["segment"], p["p0"], p["p1"]
    on = lambda name: seg == name
    assert np.all(a[on("right"), 0] == 0.5) and np.all(b[on("right"), 0] == 0.5)
    assert np.all(a[on("left"), 0] == 0.0) and np.all(b[on("left"), 0] == 0.0)
    assert np.all(a[on("pump"), 1] == 0.0) and np.all(b[on("pump"), 1] == 0.0)
    top = on("top")
    assert np.all(a[top, 1] == 0.5) and np.all((a[top, 0] >= 0.15) & (a[top, 0] <= 0.35))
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
```

Also `build_box_mesh(0.05)[0]` has the same `segment` array as `build_box_panels(0.05)` (add to an existing mesh/panels consistency test if there is one, else as `test_mesh_panels_have_segments`).

- [ ] **Step 2: Run to see them fail**

Run: `"$PY" -m pytest -q tests/test_mesh.py`
Expected: FAIL with `KeyError: 'segment'` / unexpected argument.

- [ ] **Step 3: Implement**

- `panels_from_segments(p0, p1, label, segment=None)` stores `"segment"`; docstring lists the field.
- `_mesh_box`: build a segment name per boundary line next to its label (`"pump"`, `"right"`, top pieces `"gate1"`/`"gate2"`/`"top"`, `"left"`). Make the gmsh physical groups per segment name (instead of per label); read the label back from a segment -> label dict built from the same two lists. Reorder `segment` with `order` like `label`.

- [ ] **Step 4: Run the whole suite**

Run: `"$PY" -m pytest -q`
Expected: all pass.

- [ ] **Step 5: Commit**

```bash
git add radiosity/mesh.py tests/test_mesh.py
git commit -m "Panels carry the name of their boundary segment"
```

---

### Task 2: One temperature per panel; run_model and the moments use it

**Files:**
- Create: `radiosity/walls.py`
- Modify: `radiosity/solver.py` (`run_model`), `radiosity/moments.py` (`wall_moments`, `_sums`, docstrings), `show_moments.py` (`plot_moments`: centre of the temperature colours)
- Test: create `tests/test_walls.py`; modify `tests/test_solver.py`, `tests/test_moments.py`, `tests/test_run.py` (`test_T_wall_passed_through`)

**Interfaces:**
- Consumes: `panels["segment"]` from Task 1 (falls back to `panels["label"]` when absent).
- Produces (in `radiosity/walls.py`):
  - `wall_segments(panels) -> list[str]`: names of the non-gate segments (gate = label starting with "gate"), in order of first appearance along the boundary. Box: `["pump", "right", "top", "left"]`.
  - `panel_temperatures(panels, T_wall) -> tuple[dict[str, float], np.ndarray]`: `(per-segment dict for every wall segment, per-panel (N,) [K] with NaN on gate panels)`. Raises `ValueError` whose message contains `T_wall` and the offending segment(s), listing the valid names for missing/unknown ones.
  - `mean_wall_temperature(panels, T_panel) -> float`: length-weighted mean over the non-gate panels [K].
- `run_model(...)` result: `"T_wall"` becomes the per-segment dict (always a dict, also for a number input); new `"T_panel"` (N,).
- `wall_moments(points, panels, J, T_wall)`: `T_wall` scalar or (N,) per panel (gate entries ignored).
- `_sums` uses `result["T_panel"]`.

- [ ] **Step 1: Write the failing tests**

`tests/test_walls.py` (box at mesh 0.05; `MIXED = {"pump": 77.0, "right": 450.0, "top": 300.0, "left": 300.0}`):
- `test_wall_segments_box`: `wall_segments(box) == ["pump", "right", "top", "left"]`.
- `test_wall_segments_no_top`: with `gate1=(0.0, 0.25), gate2=(0.25, 0.5)` → `["pump", "right", "left"]`; `panel_temperatures(p, {"pump": 1.0, "right": 1.0, "top": 1.0, "left": 1.0})` raises `ValueError` matching `top`.
- `test_number_sets_every_wall`: `T, Tp = panel_temperatures(box, 450.0)` → `T == {s: 450.0 for s in wall_segments(box)}`; `Tp` 450 on non-gate panels, NaN on gate panels.
- `test_table_per_segment`: `Tp[box["segment"] == s] == MIXED[s]` for every s.
- `test_ints_accepted`: `{"pump": 77, "right": 450, "top": 300, "left": 300}` → values are `float`.
- `test_missing_segment` (match `T_wall.*left`), `test_unknown_segment` (extra `"gate1": 300.0`, match `T_wall.*gate1`).
- `test_bad_temperature`, parametrized over `0.0, -1.0, nan, inf`, both as the number and as `MIXED | {"right": T}` → `ValueError` matching `T_wall`.
- `test_no_segment_field`: a dict copy of box without `"segment"` works with a number and uses labels as names.
- `test_mean_wall_temperature`: `mean_wall_temperature(box, Tp)` for MIXED `== approx((77*0.5 + 450*0.5 + 300*0.2 + 300*0.5) / 1.7, rel=1e-12)`.

`tests/test_solver.py`:
- `test_run_model_stores_T_wall`: now `r["T_wall"] == {s: 600.0 for s in ("pump", "right", "top", "left")}` and `r["T_panel"].shape == r["J"].shape`.
- `test_T_wall_leaves_fluxes_unchanged`: also compare a MIXED run with the 300 K run, and also `pumped` and `leaving`.

`tests/test_moments.py`:
- `test_wall_moments_per_panel`: on box 0.05 with some J (e.g. a `run_model` result), panels split by `right` vs the rest with temperatures 600 and 300: `wall_moments(pts, panels, J, T_panel)` equals `wall_moments(pts, panels, J*mask_right, 600) + wall_moments(pts, panels, J*~mask_right, 300)` (n, nu, Mom; rtol 1e-12).
- `test_uniform_table_equals_number`: `moments_on_mesh` of `run_model(0.05, T_wall=450.0)` and of the uniform table: `np.array_equal` on n, u, T, p.
- `test_mixed_walls_finite`: `moments_on_mesh(run_model(0.05, T_wall=MIXED))`: n, T, p finite everywhere.

`tests/test_run.py`:
- `test_T_wall_passed_through`: `out["det"]["T_wall"] == {s: 600.0 for s in ("pump", "right", "top", "left")}`.

- [ ] **Step 2: Run to see them fail**

Run: `"$PY" -m pytest -q tests/test_walls.py tests/test_solver.py tests/test_moments.py`
Expected: FAIL (`radiosity.walls` does not exist; `T_panel` missing).

- [ ] **Step 3: Implement**

- `radiosity/walls.py` with the three functions above.
- `run_model`: replace the T_wall check with `T_seg, T_panel = panel_temperatures(panels, T_wall)`, before any heavy work (right after building the panels); store `"T_wall": T_seg, "T_panel": T_panel`. Docstring: T_wall is a number or a dict segment -> K.
- `wall_moments`: `beta` per wall panel (broadcast a scalar to the panels); the sums become e.g. `(theta * np.sqrt(beta / np.pi)) @ Jw` and `c` per panel inside the products. Docstring: derivation.md item 3 with beta_i per panel.
- `_sums`: `result["T_panel"]`. Module and `moments` docstrings: walls at their panel's temperature.
- `plot_moments`: `t0 = mean_wall_temperature(r["panels"], r["T_panel"])`; docstring "centred on the mean wall temperature" (equals T_wall when uniform, so the existing 600 K figure test keeps passing).

- [ ] **Step 4: Run the whole suite**

Run: `"$PY" -m pytest -q`
Expected: all pass.

- [ ] **Step 5: Commit**

```bash
git add radiosity/walls.py radiosity/solver.py radiosity/moments.py show_moments.py tests/test_walls.py tests/test_solver.py tests/test_moments.py tests/test_run.py
git commit -m "One temperature per panel from T_wall per segment; moments use it"
```

---

### Task 3: Monte Carlo re-emits at the temperature of the panel hit

**Files:**
- Modify: `montecarlo/tpmc.py` (`sample_diffuse` docstring, `_run_batch`, `run_tpmc`)
- Test: `tests/test_tpmc.py`, `tests/test_compare_moments.py`

**Interfaces:**
- Consumes: `panel_temperatures(panels, T_wall)` from Task 2.
- Produces: `run_tpmc(..., T_wall=300.0, ...)` with `T_wall` a number or a dict segment -> K, checked by `panel_temperatures` (bad input raises `ValueError` naming T_wall). `_run_batch(..., T_panel, ...)` takes the (N,) array instead of `T_wall`. `sample_diffuse(rng, k, T)` with `T` scalar or (k,).

- [ ] **Step 1: Write the failing tests**

`tests/test_tpmc.py`:
- `test_diffuse_per_particle_temperature`: `k = 200_000`, `T = np.r_[np.full(k, 100.0), np.full(k, 900.0)]`, `_, v_t, _ = sample_diffuse(rng, 2 * k, T)`: the std of each half is `sqrt(K_B*T/M_D2)` within 1 %.
- `test_tpmc_uniform_table_same_as_number`: `run_tpmc(box, 0.3, None, n_particles=2000, seed=1, T_wall=450.0, grid=(2, 2))` and the same with `{s: 450.0 for s in wall_segments(box)}`: `np.testing.assert_array_equal` on cells `n`, `T`, `u`.
- `test_tpmc_mixed_walls_finite_cells`: with MIXED and `grid=(2, 2)`, `n_particles=2000`: cells `n` and `T` finite.
- `test_tpmc_rejects_bad_T_wall`: `run_tpmc(box, T_wall={"pump": 77.0})` raises `ValueError` matching `T_wall`.

`tests/test_compare_moments.py`: move the assertion loop of `test_cell_moments_match_tpmc` into a helper `_assert_agree(det, mc)`, and add

```python
@pytest.mark.slow
def test_cell_moments_match_tpmc_mixed_walls():
    T_wall = {"pump": 77.0, "right": 600.0, "top": 300.0, "left": 450.0}
    det, mc = compare_moments(0.01, 0.3, _gates((0.0, 0.0, 0.0)), 200_000, 12345, T_wall=T_wall)
    _assert_agree(det, mc)
```

- [ ] **Step 2: Run to see them fail**

Run: `"$PY" -m pytest -q tests/test_tpmc.py`
Expected: FAIL (dict T_wall not accepted; the bad dict is not rejected).

- [ ] **Step 3: Implement**

`run_tpmc` calls `panel_temperatures(panels, T_wall)` first (before any tracking) and passes `T_panel` to `_run_batch`; there `sample_diffuse(rng, len(i), T_panel[i])`. Docstrings say T_wall is a number or a dict segment -> K.

- [ ] **Step 4: Run the whole suite, then the new slow test**

Run: `"$PY" -m pytest -q`, then `"$PY" -m pytest -q -m slow tests/test_compare_moments.py -k mixed`
Expected: all pass; the slow test passes (rms z < 1.3, max |z| < 5 for n, T, u_x, u_y).

- [ ] **Step 5: Commit**

```bash
git add montecarlo/tpmc.py tests/test_tpmc.py tests/test_compare_moments.py
git commit -m "Monte Carlo: re-emission at the temperature of the panel hit"
```

---

### Task 4: Input file, header line and temperature map

**Files:**
- Modify: `run.py` (`WALLS`, `SCHEMA`, `_check_value`, `load_case`, `describe`), `case.toml` (T_wall comment)
- Modify: `docs/specs/2026-12-04-input-file-design.md` (one status line), `docs/specs/2026-12-08-wall-temperature-per-segment-design.md` (status: implemented)
- Test: `tests/test_run.py`

**Interfaces:**
- Consumes: `wall_segments`, `mean_wall_temperature` from Task 2; `run_model` / `run_tpmc` accepting a dict.
- Produces: `case["T_wall"]`: float, or dict with exactly the keys of `WALLS = ("pump", "right", "top", "left")` (box wall segments, next to `GATES` and `CENTRE`).

- [ ] **Step 1: Write the failing tests** (in `tests/test_run.py`; `TABLE = 'T_wall = { pump = 77.0, right = 450.0, top = 300.0, left = 300.0 }'`)

- `test_T_wall_table_loads`: edit `"T_wall = 300.0"` → TABLE; `case["T_wall"] == {"pump": 77.0, "right": 450.0, "top": 300.0, "left": 300.0}`.
- `test_T_wall_table_errors`, parametrized (edit of the T_wall line, error regex):
  - `{ pump = 77.0, right = 450.0, top = 300.0 }` → `r"model\.T_wall\.left: missing"`
  - TABLE plus `gate1 = 300.0` → `r"model\.T_wall\.gate1: unknown key"`
  - `right = -1.0` → `r"model\.T_wall\.right: must be > 0"`
  - `right = nan` → `r"model\.T_wall\.right"`
  - `right = "hot"` → `r"model\.T_wall\.right"`
  - `T_wall = [300.0]` → `r"model\.T_wall: must be a number or a table"`
- `test_walls_match_box`: `list(run.WALLS) == wall_segments(build_box_panels(0.05))`.
- `test_T_wall_table_runs`: switches `moments`, `compare_moments` with TABLE, particles 2000, grid 4 (as `test_tpmc_runs_once`): `out["det"]["T_wall"] == TABLE dict`; `run_tpmc` received the TABLE dict (`_count`); the printed header contains `right 450 K`.
- `test_moments_figure_centred_on_mean_wall_T`: with TABLE, the `TwoSlopeNorm` `vcenter == approx(mean_wall_temperature(det["panels"], det["T_panel"]))`.

- [ ] **Step 2: Run to see them fail**

Run: `"$PY" -m pytest -q tests/test_run.py`
Expected: FAIL (a table is rejected as "must be a finite number").

- [ ] **Step 3: Implement**

- `SCHEMA["model"]["T_wall"] = "temperature"`; `_check_value` kind `"temperature"`: a finite number → float; a dict → `_check_keys("model.T_wall", v, WALLS, errors)` and each value a finite number → dict of floats; anything else → `"model.T_wall: must be a number or a table { pump = .., right = .., top = .., left = .. }, got ..."`. The > 0 check covers the number and each table value (`model.T_wall.right: must be > 0, got -1.0`); drop T_wall from the `ranges` list.
- `describe`: number → `T_wall 300 K` (as now); dict → `T_wall pump 77 K, right 450 K, top 300 K, left 300 K`.
- `case.toml`: `T_wall = 300.0        # [K], all walls and the pump; per segment: { pump = 77.0, right = 300.0, top = 300.0, left = 300.0 }`.
- Input-file spec, one line at the end: "Superseded 2026-12-08: T_wall may also be a table per segment (docs/specs/2026-12-08-wall-temperature-per-segment-design.md)." Design spec status line: "implemented 2026-12-08 (docs/plans/2026-12-08-wall-temperature-per-segment.md)".

- [ ] **Step 4: Run the whole suite and try the input file**

Run: `"$PY" -m pytest -q`; then a copy of `case.toml` in the scratchpad with the per-segment table, only `moments = 1`, `save = 0`, run by `"$PY" run.py <copy>` with `MPLBACKEND=Agg`.
Expected: all tests pass; the header prints the four segment temperatures and the box-centre line.

- [ ] **Step 5: Commit**

```bash
git add run.py case.toml tests/test_run.py docs/specs/2026-12-04-input-file-design.md docs/specs/2026-12-08-wall-temperature-per-segment-design.md
git commit -m "Input file: T_wall per segment; header and temperature map follow it"
```
