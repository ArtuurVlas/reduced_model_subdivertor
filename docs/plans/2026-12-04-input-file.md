# Input File (`case.toml` + `run.py`) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** One input file `case.toml` sets every input of a run and which outputs to make; `run.py` reads it and produces them, optionally saving everything to a results folder.

**Architecture:** A new top-level script `run.py` with small functions: `load_case` (read + check the TOML into the dicts the existing functions take), `run_case` (run the model and the Monte Carlo at most once each, make the switched-on outputs) and `main` (command line, saving). It only calls existing functions; no existing file changes except `.gitignore`.

**Tech Stack:** Python 3.13 (WinPython) with `tomllib` (standard library), numpy, matplotlib, pytest. No new packages.

**Spec:** `docs/specs/2026-12-04-input-file-design.md`

## Global Constraints

- Interpreter: `PY="/c/Workdir/Programs/WinPython 3.13/WPy64-313130/python/python.exe"`; run `"$PY" -m pytest -p no:warnings` from the project root.
- No change to any existing file in `radiosity/`, `montecarlo/`, `show_*.py`, `compare.py`, `tests/`. Only `.gitignore` gains the line `results/`.
- No new packages; read TOML with `tomllib`. No classes. SI units in docstrings.
- A missing or unknown key is an error (`ValueError` naming the key, e.g. `"model.zetta"`); never a silent default.
- At least one Maxwellian with n > 0 over both gates (else `ValueError` "no inflow").
- Switches are 0 or 1; `mesh_size > 0`; `0 <= zeta <= 1`; `T_wall > 0`; Maxwellian `n >= 0`, `T > 0`, `V` 3 numbers; `particles`, `grid` positive integers; `seed` integer.
- `run_model` runs once per run; `run_tpmc` at most once per run.
- Figures saved at dpi 120; results folder `results/YYYY-MM-DD_HHMMSS/` next to `run.py`, suffix `_2`, `_3`, ... if it exists.
- After each task: all tests pass, commit, short summary, STOP for the user's OK.

## Review Focus

1. A TOML value of the wrong type (`zeta = "0.3"`, `particles = 2e5` which TOML reads as a float, `switch = true`) → a clear `ValueError`, not a crash deep in numpy → test in Task 1.
2. Integers where floats are expected (`T = 300`, `V = [0, 0, 0]`, `mesh_size = 1`) are accepted → test in Task 1.
3. All switches 0 → nothing is computed (no gmsh, no model run), no error → test in Task 2.
4. A gate with an empty `maxwellians` list and the other gate with inflow runs through results and moments → test in Task 2; both gates empty (or all n = 0) → `ValueError` "no inflow" when reading, since the existing code would give 0/0 = NaN fractions → test in Task 1.
5. Two saves within the same second do not overwrite each other → test in Task 3.

---

### Task 1: `case.toml` and `load_case`

**Files:**
- Create: `case.toml` (exactly the file in spec section 4, all values as there), `run.py`, `tests/test_run.py`

**Interfaces:**
- Produces: `run.load_case(path) -> dict` with keys
  - `"run"`: dict `{"mesh", "results", "moments", "compare", "compare_moments", "save"}` → int 0/1
  - `"mesh_size"` [m], `"zeta"` [-], `"T_wall"` [K]: float
  - `"gates"`: `{"gate1": [comp, ...], "gate2": [...]}`, `comp = {"n": float, "T": float, "V": np.ndarray (3,)}` (the input `run_model` and `run_tpmc` take)
  - `"particles"`, `"seed"`, `"grid"`: int
  - `"path"`: the `pathlib.Path` that was read (Task 3 copies it)

- [ ] **Step 1: Write the failing tests** in `tests/test_run.py`. Helper `_write(tmp_path, text)` writes a TOML file and returns its path; `BASE` = the text of `case.toml` read from the project root, edited with `str.replace` per test.

```python
def test_shipped_case_loads():            # load_case("case.toml"): mesh_size 0.01, zeta 0.3, T_wall 300.0,
                                          # particles 200000, seed 12345, grid 10, run["results"] == 1,
                                          # gates equal to default_gates() (n, T equal, V via np.array_equal)
def test_missing_key():                   # remove the "zeta = 0.3" line -> ValueError, "model.zeta" in message
def test_unknown_key():                   # "zeta =" -> "zetta =" -> ValueError, "model.zetta" in message
def test_unknown_section():               # add "[gate3]\nmaxwellians = []" -> ValueError, "gate3" in message
def test_switch_must_be_0_or_1():         # "results = 1" -> "results = 2"; and "= true" -> ValueError, "run.results"
def test_wrong_types():                   # zeta = "0.3"; particles = 2e5; V = [0, 0] -> ValueError each
def test_ranges():                        # mesh_size = 0; zeta = 1.5; T_wall = -1; n = -1 -> ValueError each
def test_ints_accepted_as_floats():       # T = 300, V = [0, 0, 0], mesh_size = 1 -> loads, values are float
def test_two_maxwellians_and_empty_gate():# gate1 two lines -> len 2, second comp values as written;
                                          # gate2 "maxwellians = []" -> gates["gate2"] == []
def test_maxwellian_keys_strict():        # extra key "m = 1" or missing "T" in a Maxwellian -> ValueError
def test_no_inflow():                     # both gates "maxwellians = []", or all n = 0 -> ValueError, "no inflow"
```

- [ ] **Step 2: Run** `"$PY" -m pytest tests/test_run.py -p no:warnings`. Expected: FAIL (`ModuleNotFoundError: run`).

- [ ] **Step 3: Implement** `case.toml` and `load_case(path)` in `run.py` (module docstring with usage, as the other scripts). Read with `tomllib.load` (binary mode). Check the key set of every section against a fixed schema and report every missing/unknown key as `section.key`. A float field accepts `int` or `float` but not `bool` (bool is a subclass of int in Python); an int field accepts only `int` (not `bool`).

- [ ] **Step 4: Run** `"$PY" -m pytest -p no:warnings`. Expected: all PASS (old tests unchanged).

- [ ] **Step 5: Commit** `git add case.toml run.py tests/test_run.py` → `"Add case.toml input file and its reader"`. Summary, STOP.

---

### Task 2: `run_case`: model once, Monte Carlo at most once, the outputs

**Files:**
- Modify: `run.py`, `tests/test_run.py`

**Interfaces:**
- Consumes: `load_case` dict (Task 1). Existing: `radiosity.solver.run_model(mesh_size, zeta, gates)`; `radiosity.mesh.build_box_mesh(mesh_size)`; `radiosity.moments.moments(points, r, T_wall)`, `moments_on_mesh(r, T_wall)`, `cell_average(r, nx, ny, T_wall=...)`; `montecarlo.tpmc.run_tpmc(panels, zeta, gates, n_particles=, seed=, T_wall=, grid=)`; `show_mesh.plot_panels(panels, ax)`; `show_results.plot_results(r, mc=None)`; `show_moments.plot_moments(r, m)` and module constant `show_moments.T_WALL`; `compare.print_comparison(det, mc)`, `print_moment_comparison(det_cells, mc_cells)`, `plot_moment_comparison(det_cells, mc_cells)`.
- Produces: `run.run_case(case) -> dict` with keys (present only when computed): `"det"` (run_model result), `"moments"` (moments_on_mesh dict), `"mc"` (run_tpmc result), `"cells"` (cell_average dict), `"figures"`: dict output name → matplotlib Figure, names `"mesh"`, `"results"`, `"moments"`, `"compare"`, `"compare_moments"`, in the order of the `[run]` section. Prints the header line and the tables to stdout; never calls `plt.show()`.

- [ ] **Step 1: Write the failing tests** (cases from `load_case` of an edited `BASE` with `mesh_size = 0.05`; `matplotlib.use("Agg")` at the top of the test file; close figures after each test)

```python
def test_all_off_computes_nothing(monkeypatch):   # all switches 0; monkeypatch run.run_model and run.build_box_mesh
                                                  # to raise -> run_case returns {"figures": {}}
def test_results_and_moments(capsys):             # results=1, moments=1: figures keys == ["results", "moments"];
                                                  # out contains "pumped" and "box centre";
                                                  # det["pumped_fraction"] == run_model(0.05, 0.3, gates)["pumped_fraction"]
def test_T_wall_passed_through():                 # T_wall = 600, moments=1: out["moments"]["T"] equal (rtol 1e-12)
                                                  # to moments_on_mesh(out["det"], 600.0)["T"]; show_moments.T_WALL == 600
def test_model_runs_once(monkeypatch):            # results=moments=compare=compare_moments=1, wrap run.run_model
                                                  # with a counter -> called once
def test_tpmc_runs_once(monkeypatch):             # compare=compare_moments=1, particles=2000, grid=4; wrap
                                                  # run.run_tpmc with a recorder -> called once, kwargs T_wall
                                                  # == case T_wall, grid == (4, 4); out["cells"]["n"].shape == (16,)
def test_compare_without_grid(monkeypatch):       # compare=1 only -> run_tpmc called with grid None
def test_empty_gate_runs():                       # gate2 maxwellians = [], results=moments=1 -> no error,
                                                  # det["leaving"]["gate2"] > 0 (gas from gate1 leaves via gate2)
def test_mesh_figure():                           # mesh=1 only -> figures == ["mesh"], run_model not needed
```

- [ ] **Step 2: Run** `"$PY" -m pytest tests/test_run.py -p no:warnings`. Expected: new tests FAIL (`AttributeError: run_case`).

- [ ] **Step 3: Implement** `run_case(case)` in `run.py` as spec section 5, steps 2-4. Import the existing functions into `run`'s namespace (`from radiosity.solver import run_model`, ...) so the tests can monkeypatch `run.run_model`, `run.run_tpmc`, `run.build_box_mesh`. Helpers: `describe(case) -> str` (header line: mesh size, zeta, T_wall, each gate's Maxwellians; particles/seed/grid when a comparison is on) and `print_fractions(r)` (the table `show_results.py` prints in its `__main__`: inflow, pumped, out per gate; columns rate [1/(s m)] and fraction). Moments box centre: the line `show_moments.py` prints, at point (0.25, 0.25) with `T_wall`. Set `show_moments.T_WALL = case["T_wall"]` before `plot_moments`. Mesh figure: as `show_mesh.py` `__main__` (grey `triplot` + `plot_panels`, same title), on `build_box_mesh(case["mesh_size"])`.

- [ ] **Step 4: Run** `"$PY" -m pytest -p no:warnings`. Expected: all PASS.

- [ ] **Step 5: Commit** `"run.py: run the switched-on outputs from case.toml"`. Summary, STOP.

---

### Task 3: Saving and the command line

**Files:**
- Modify: `run.py`, `tests/test_run.py`, `.gitignore` (add one line `results/`)

**Interfaces:**
- Consumes: `load_case`, `run_case` (Tasks 1-2).
- Produces:
  - `run.new_results_dir(root) -> pathlib.Path`: creates and returns `root / "results" / "YYYY-MM-DD_HHMMSS"` (local time), or with `_2`, `_3`, ... appended if that exists.
  - `run.main(argv=None, root=None)`: `argv` = list of command-line args (optional path to a TOML file, default `case.toml` next to `run.py`); `root` = folder for `results/` (default: the folder of `run.py`; tests pass `tmp_path`). Returns the results folder when saving, else `None`.

- [ ] **Step 1: Write the failing tests**

```python
def test_save_writes_folder(tmp_path):     # case file in tmp_path with save=1, results=1, moments=1, mesh_size 0.05;
                                           # d = main([str(case_file)], root=tmp_path): d.parent == tmp_path/"results";
                                           # files {"case.toml","results.png","moments.png","summary.txt"};
                                           # case.toml bytes equal the input file; summary.txt contains "pumped"
def test_summary_also_printed(tmp_path, capsys):  # same run: "pumped" also in capsys stdout
def test_same_second_no_overwrite(tmp_path, monkeypatch):  # freeze the time used for the name (monkeypatch the
                                           # clock function run.py uses); two calls of new_results_dir(tmp_path)
                                           # -> two different existing folders, second name ends with "_2"
def test_no_save_no_folder(tmp_path, monkeypatch):  # save=0: monkeypatch run.plt.show to a no-op;
                                           # main(...) returns None and tmp_path/"results" does not exist
def test_bad_file_message(tmp_path):       # a case file with an unknown key: main raises ValueError naming the key
```

- [ ] **Step 2: Run** `"$PY" -m pytest tests/test_run.py -p no:warnings`. Expected: new tests FAIL (`AttributeError: main`).

- [ ] **Step 3: Implement** `new_results_dir` and `main` in `run.py`, plus `if __name__ == "__main__": main()`. Load first (so a bad file fails before anything is created). When saving, capture stdout with a small writer that writes to both the screen and a string buffer (`contextlib.redirect_stdout`), then write `summary.txt` (UTF-8), copy the input file with `shutil.copyfile` as `case.toml`, and save each figure as `<name>.png` at dpi 120; close the figures, do not show them. Without saving: `plt.show()`. Add `results/` to `.gitignore`.

- [ ] **Step 4: Run** `"$PY" -m pytest -p no:warnings`. Expected: all PASS. Then `git diff --stat HEAD~2 -- radiosity montecarlo show_*.py compare.py tests/test_[!r]*.py` shows nothing (no existing file changed).

- [ ] **Step 5: Manual check:** `"$PY" run.py` with the shipped `case.toml` (results + moments on): the table and the centre line print, two figure windows open. Then set `save = 1`, run again: a new folder under `results/` with 4 files. Set `save = 0` back before committing.

- [ ] **Step 6: Commit** `git add run.py tests/test_run.py .gitignore` → `"run.py: save switch writes a results folder; command line"`. Summary, STOP.
