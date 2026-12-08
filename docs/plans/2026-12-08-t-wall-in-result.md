# T_wall in the model result: implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** The wall temperature is given once, to `run_model`, and stored in its result. Every later step (moments, cell averages, plots, Monte Carlo comparison) takes it from there. No 300 K defaults are left downstream, and no global variable holds it.

**Architecture:** `run_model(..., T_wall=300.0)` checks T_wall and stores `result["T_wall"]`. The fluxes do not use it, because the wall temperature drops out of the flux problem (derivation.md Step 3). `moments`, `moments_on_mesh` and `cell_average` lose their `T_wall` argument and read `result["T_wall"]`. `show_moments.plot_moments` reads `r["T_wall"]`, and the global `show_moments.T_WALL` is removed. `run_tpmc` keeps its own `T_wall` argument: the Monte Carlo is the independent check and never reads the deterministic result, so its callers pass the input T_wall (`case["T_wall"]` in run.py, the `T_wall` argument in compare.py), exactly as they pass it to `run_model` (user decision 2026-12-08).

**Tech Stack:** Python 3.13 (WinPython), numpy, matplotlib, pytest. No new packages.

**Spec:** none separate (small change). The design decisions are listed under Global Constraints and were proposed in chat on 2026-12-08 (user's note 4, "T_wall handled strangely").

## Global Constraints

- Interpreter: `PY="/c/Workdir/Programs/WinPython 3.13/WPy64-313130/python/python.exe"`; run `"$PY" -m pytest -q` from the project root.
- Physics unchanged: no change to F, Y, the solve, fluxes or fractions. For the same T_wall, every number is identical to before (the existing tests stay green, apart from the edits listed below).
- One default for T_wall in the deterministic chain: `run_model(..., T_wall=300.0)`. The only other default stays in `run_tpmc` (unchanged).
- `run_model` raises `ValueError` whose message contains `"T_wall"` unless `T_wall > 0` and finite.
- `moments(points, result, *, n_gauss=64)`: `n_gauss` becomes keyword-only. An old call `moments(pts, r, 600.0)` must raise `TypeError`, not silently use 600 as `n_gauss`.
- `wall_moments(points, panels, J, T_wall)` keeps its explicit argument. It is the low-level kernel, used by tests with hand-made panels.
- Keep the user's uncommitted docstring and comment edits in `run.py`, `radiosity/moments.py` and `radiosity/solver.py` exactly as they are. Commit them first, separately, as decided with the user.
- Few, short comments (project style). Docstrings state units.
- After each task: all tests pass, commit, short summary, STOP for the user's OK.

## Review Focus

1. An old positional call `moments(pts, r, 600.0)`, `moments_on_mesh(r, 600.0)` or `cell_average(r, 4, 4, 4, 600.0)` must fail loudly (`TypeError`), not run at 300 K or with a wrong `n_gauss`. Test in Task 1.
2. `T_wall` of 0, negative, nan or inf passed to `run_model` directly (outside run.py's input check) gives a `ValueError` naming T_wall. Test in Task 1.
3. Changing T_wall must change n, u, T and p but leave J, Y, the fractions and the pumped rate bit-identical. Test in Task 1.
4. With only `compare` or `compare_moments` switched on, the Monte Carlo still gets the case's T_wall. Covered by the existing `test_tpmc_runs_once` (T_wall 450), kept in Task 2.
5. The `moments` figure at T_wall = 600 K centres its temperature colours on 600 and draws arrows from moments at 600 K, with no global left behind (`show_moments` has no `T_WALL`). Test in Task 2.

---

### Task 1: `run_model` stores T_wall; the moments read it

**Files:**
- Modify: `radiosity/solver.py` (`run_model`)
- Modify: `radiosity/moments.py` (`_sums`, `moments`, `moments_on_mesh`, `cell_average`, and the module and function docstrings)
- Test: `tests/test_solver.py`, `tests/test_moments.py`

**Interfaces:**
- Produces:
  - `run_model(mesh_size=0.01, zeta_pump=0.3, gates=None, T_wall=300.0) -> dict`, with the new key `"T_wall"` [K] (float).
  - `moments(points, result, *, n_gauss=64) -> dict`
  - `moments_on_mesh(result) -> dict`
  - `cell_average(result, nx=10, ny=10, n_q=4) -> dict`
  - `_sums(points, result, n_gauss)` (internal)

- [ ] **Step 1: Write the failing tests**

In `tests/test_solver.py`:
```python
def test_run_model_stores_T_wall():
    assert run_model(0.05)["T_wall"] == 300.0
    assert run_model(0.05, 0.3, T_wall=450.0)["T_wall"] == 450.0

@pytest.mark.parametrize("T", [0.0, -1.0, float("nan"), float("inf")])
def test_run_model_rejects_bad_T_wall(T):
    with pytest.raises(ValueError, match="T_wall"):
        run_model(0.05, 0.3, T_wall=T)

def test_T_wall_leaves_fluxes_unchanged():
    a, b = run_model(0.05, 0.3, DRIFT, T_wall=300.0), run_model(0.05, 0.3, DRIFT, T_wall=600.0)
    for key in ("J", "Phi", "Y", "emitted", "arriving"):
        assert np.array_equal(a[key], b[key])
    assert a["pumped_fraction"] == b["pumped_fraction"]
```
(`DRIFT` is the existing drifting-gate dict in test_solver.py; if it has another name there, use that one.)

In `tests/test_moments.py`:
```python
def test_moments_use_result_T_wall():
    r = run_model(0.05, 0.3, DRIFT, T_wall=600.0)
    m = moments(INSIDE, r)
    wn = wall_moments(INSIDE, r["panels"], r["J"], 600.0)[0]
    gn = gate_moments(INSIDE, r["panels"], r["gates"])[0]
    np.testing.assert_allclose(m["n"], wn + gn, rtol=1e-12)

def test_uniform_maxwellian_at_600K():
    # no pump, gates at rest at T_wall: a uniform Maxwellian at 600 K everywhere (item 6, check 2)
    g = {"n": 1e19, "T": 600.0, "V": np.zeros(3)}
    gates = {"gate1": [g], "gate2": [dict(g)]}
    r = run_model(0.02, 0.0, gates, T_wall=600.0)
    m = moments(INSIDE, r)
    assert np.allclose(m["n"], 1e19, rtol=1e-6, atol=0)
    assert np.allclose(m["T"], 600.0, rtol=1e-8, atol=0)
    assert np.allclose(cell_average(r, nx=2, ny=2)["T"], 600.0, rtol=1e-6, atol=0)
    mesh = moments_on_mesh(run_model(0.05, 0.0, gates, T_wall=600.0))
    assert np.allclose(mesh["T"], 600.0, rtol=1e-6, atol=0)

def test_old_T_wall_arguments_fail_loudly():
    r = run_model(0.05)
    with pytest.raises(TypeError):
        moments(INSIDE, r, 600.0)
    with pytest.raises(TypeError):
        moments_on_mesh(r, 600.0)
    with pytest.raises(TypeError):
        cell_average(r, 4, 4, 4, 600.0)
```

- [ ] **Step 2: Run them to see them fail**

Run: `"$PY" -m pytest -q tests/test_solver.py tests/test_moments.py`
Expected: the new tests FAIL (`T_wall` is an unexpected keyword for `run_model`, or `KeyError: 'T_wall'`).

- [ ] **Step 3: Implement**

- `run_model(mesh_size=0.01, zeta_pump=0.3, gates=None, T_wall=300.0)`: raise `ValueError(f"T_wall must be a finite temperature > 0 [K], got {T_wall}")` unless `np.isfinite(T_wall) and T_wall > 0`. Add `"T_wall": float(T_wall)` to the returned dict. The docstring says that T_wall [K] is stored for the moments and does not affect the fluxes.
- `_sums(points, result, n_gauss)` passes `result["T_wall"]` to `wall_moments`.
- `moments(points, result, *, n_gauss=64)`, `moments_on_mesh(result)` and `cell_average(result, nx=10, ny=10, n_q=4)` lose `T_wall`. The docstrings say that the wall temperature comes from `result["T_wall"]`.

- [ ] **Step 4: Run the whole suite**

Run: `"$PY" -m pytest -q`
Expected: the new tests PASS. Failures are expected only in `tests/test_run.py` (run.py still passes T_wall to the moments functions); Task 2 fixes those. Everything else passes.

- [ ] **Step 5: Commit**

```bash
git add radiosity/solver.py radiosity/moments.py tests/test_solver.py tests/test_moments.py
git commit -m "T_wall stored in the run_model result; moments read it from there"
```

---

### Task 2: run.py and show_moments take T_wall from the result

**Files:**
- Modify: `run.py` (`run_case`, the import of `show_moments`)
- Modify: `show_moments.py` (remove `T_WALL`; `plot_moments`; the `__main__` block)
- Modify: `docs/specs/2026-12-03-moments-design.md`, `docs/specs/2026-12-04-input-file-design.md` (one status line each)
- Test: `tests/test_run.py`

**Interfaces:**
- Consumes: `run_model(..., T_wall=...)`, `moments(points, result)`, `moments_on_mesh(result)` and `cell_average(result, nx, ny)` from Task 1.
- Produces: `plot_moments(r, m, n_arrows=10)`, which uses `r["T_wall"]` for the centre of the temperature colours and for the arrow moments.

- [ ] **Step 1: Update the tests**

In `tests/test_run.py`:
- `test_T_wall_passed_through`: drop the `monkeypatch` line. Compare with `moments_on_mesh(out["det"])["T"]`. Replace the last line with `assert out["det"]["T_wall"] == 600.0`.
- `test_flow_arrows_use_T_wall`: drop the `monkeypatch` line. `expected = moments(np.column_stack([q.X, q.Y]), out["det"])["u"]`.
- New test:
```python
def test_moments_figure_centred_on_T_wall(tmp_path):
    from matplotlib.colors import TwoSlopeNorm
    case = _case(tmp_path, ("moments",), edits=[("T_wall = 300.0", "T_wall = 600.0")])
    out = run_case(case)
    norms = [c.norm for ax in out["figures"]["moments"].axes for c in ax.collections
             if isinstance(c.norm, TwoSlopeNorm)]
    assert norms and all(nm.vcenter == 600.0 for nm in norms)   # contour (+ its colour bar)
    assert not hasattr(show_moments, "T_WALL")
```
- `test_model_runs_once`: also assert `calls[0]["T_wall"] == 300.0`. That requires run.py to pass `T_wall=` as a keyword.

- [ ] **Step 2: Run them to see them fail**

Run: `"$PY" -m pytest -q tests/test_run.py`
Expected: FAIL. run.py still passes T_wall to the moments functions, which now raise `TypeError`, and `show_moments.T_WALL` still exists.

- [ ] **Step 3: Implement**

- `run_case`:
  - `run_model(case["mesh_size"], case["zeta"], case["gates"], T_wall=case["T_wall"])`;
  - `moments_on_mesh(det)`, `moments(CENTRE, det)`, `cell_average(det, grid, grid)`;
  - delete the line `show_moments.T_WALL = T_wall`;
  - `run_tpmc(..., T_wall=case["T_wall"], ...)` (unchanged: the Monte Carlo takes T_wall from the input file, never from `det`).

  Replace `import show_moments` with `from show_moments import plot_moments` and call `plot_moments(det, m)`. The local `T_wall` variable in `run_case` is then unused: remove it, and keep `grid`.
- `show_moments.py`:
  - delete `T_WALL = 300.0`;
  - in `plot_moments`, `t0 = r["T_wall"]` replaces `T_WALL` in the `TwoSlopeNorm` lines, and the arrow call becomes `moments(..., r)`;
  - the docstring line "colours centred on the 300 K wall temperature" becomes "centred on the wall temperature".
- Each of the two specs gets one line at the end: "Superseded 2026-12-08: T_wall is stored in the run_model result; moments, cell_average and plot_moments read it there (docs/plans/2026-12-08-t-wall-in-result.md)."

- [ ] **Step 4: Run the whole suite**

Run: `"$PY" -m pytest -q`
Expected: all pass, except possibly `show_moments.py`/`compare.py` command-line use, which Task 3 covers (no test fails on it).

- [ ] **Step 5: Commit**

```bash
git add run.py show_moments.py tests/test_run.py docs/specs/2026-12-03-moments-design.md docs/specs/2026-12-04-input-file-design.md
git commit -m "run.py and plot_moments take T_wall from the model result; no global T_WALL"
```

---

### Task 3: standalone scripts get a `--T_wall` option

**Files:**
- Modify: `show_results.py` (`case_parser`, `describe_case`, `__main__`)
- Modify: `show_moments.py` (`__main__`)
- Modify: `compare.py` (`compare_case`, `compare_moments`, `main`, usage docstring)
- Test: `tests/test_compare.py`

**Interfaces:**
- Consumes: `run_model(..., T_wall=...)` from Task 1.
- Produces:
  - `case_parser()` with `--T_wall` (float, default 300.0, help "wall and pump temperature [K]");
  - `compare_case(mesh_size, zeta_pump, gates, n_particles, seed, T_wall=300.0)`;
  - `compare_moments(mesh_size, zeta_pump, gates, n_particles, seed, nx=10, ny=10, T_wall=300.0)`.

- [ ] **Step 1: Write the failing tests**

In `tests/test_compare.py`:
```python
def test_case_parser_T_wall():
    from show_results import case_parser
    assert case_parser().parse_args([]).T_wall == 300.0
    assert case_parser().parse_args(["--T_wall", "450"]).T_wall == 450.0

def test_compare_passes_T_wall(monkeypatch):
    import compare
    seen = {}
    real = compare.run_tpmc
    def spy(*args, **kw):
        seen.update(kw)
        return real(*args, **kw)
    monkeypatch.setattr(compare, "run_tpmc", spy)
    det, _ = compare.compare_moments(0.05, 0.3, None, 200, 1, nx=2, ny=2, T_wall=450.0)
    assert seen["T_wall"] == 450.0
```

- [ ] **Step 2: Run them to see them fail**

Run: `"$PY" -m pytest -q tests/test_compare.py`
Expected: FAIL (there is no `T_wall` option yet).

- [ ] **Step 3: Implement**

- `case_parser` adds `--T_wall`.
- `describe_case` adds `T_wall {a.T_wall:g} K` after zeta.
- In the `__main__` blocks of show_results and show_moments, `run_model(..., T_wall=a.T_wall)`.
- `compare_case` and `compare_moments` pass their own `T_wall` argument to both `run_model` and `run_tpmc` (never `det["T_wall"]`). `main` passes `a.T_wall`.
- The usage lines in the three docstrings gain `[--T_wall 300]`.

- [ ] **Step 4: Run the whole suite and try one script**

Run: `"$PY" -m pytest -q`, then `"$PY" show_moments.py --mesh 0.05 --T_wall 600 --save "C:/Users/u0191071/AppData/Local/Temp/claude/s/065258841045/scratchpad/m600.png"`
Expected: all tests pass. The script prints a box-centre line and writes the PNG, with temperature colours centred on 600 K.

- [ ] **Step 5: Commit**

```bash
git add show_results.py show_moments.py compare.py tests/test_compare.py
git commit -m "Standalone scripts: --T_wall option"
```
