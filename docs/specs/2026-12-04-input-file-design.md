# Design: one input file for a run (`case.toml` + `run.py`)

Date: 2026-12-04. Items marked **[builder call]** were not decided by the user and may
be changed.
Status: implemented on branch input-file and merged into master (2026-12-04). After the
final review the user allowed one change to an existing file: `show_moments.plot_moments`
computes the flow arrows at `T_WALL` (it used 300 K, so arrow lengths were off for
another wall temperature). The remaining review minors were fixed too: non-finite numbers
rejected, a section written as a plain value named, input errors printed without a
traceback (`CaseError`), and a run with all switches at 0 says so.

## 1. Intent

One file holds every input of a run (what to compute and with which parameters), so the
user can play with the model by editing numbers and rerunning, without typing
command-line flags. Quality of life only: no new physics.

### Goals
- `case.toml`: on/off switches (0/1) for each output, the model inputs (mesh size,
  pump zeta, one wall temperature), any number of Maxwellians per gate, Monte Carlo
  settings, and a save switch.
- `run.py`: reads the file, checks it, runs the model once and produces the switched-on
  outputs; with `save = 1` writes everything to a new results folder.

### Non-goals (later, each needs changes to existing code)
- Box size, gate positions, more/other gates, non-rectangular shapes.
- A different temperature per wall.
- Other gas species than D2.

### Anti-goals
- Changing any existing file in `radiosity/`, `montecarlo/`, `show_*.py`, `compare.py`
  or `tests/` (the user wants to read the current code first). The only existing file
  touched is `.gitignore` (one line `results/`).
- Silently falling back to a default when a key is missing or misspelled.

## 2. Decisions (user)
- One input file with everything; a run file that does what the input file says.
- Outputs chosen by 0/1 switches; saving also by a 0/1 switch.
- Second Maxwellian at a gate: one more line in that gate's `maxwellians` list.
- Monte Carlo `cells` renamed `grid` in the file.
- No changes to existing files (except `.gitignore`).

## 3. Approaches
- **New `run.py` calling the existing functions (chosen).** Everything the file sets is
  already an argument of an existing function (`run_model`, `moments_on_mesh`,
  `moments`, `cell_average`, `run_tpmc`), so no existing file needs to change.
- `run.py` that builds command lines for the existing scripts: dropped, the flags
  cannot set per-gate Maxwellians or the wall temperature.
- Extending the existing scripts with a `--case` option: dropped, changes existing files.

## 4. The input file

```toml
[run]                 # 1 = do it, 0 = skip
mesh = 0              # boundary panels + interior triangle mesh
results = 1           # pumped / leaving fractions, flux plots (show_results)
moments = 1           # n, p, T, |u| maps (show_moments)
compare = 0           # fractions and fluxes: deterministic vs Monte Carlo
compare_moments = 0   # n, T, p, u per grid cell: deterministic vs Monte Carlo
save = 0              # 1 = write everything to a new results folder

[model]
mesh_size = 0.01      # [m], gmsh rebuilds the mesh on every run
zeta = 0.3            # pump capture probability [-]
T_wall = 300.0        # [K], one temperature for all walls and the pump

[gate1]               # one line per Maxwellian; empty list = open gate, no inflow
maxwellians = [
  { n = 1e19, T = 300.0, V = [0.0, 0.0, 0.0] },   # n [m^-3], T [K], V [m/s]
]

[gate2]
maxwellians = [
  { n = 1e19, T = 300.0, V = [0.0, 0.0, 0.0] },
]

[montecarlo]
particles = 200000    # number of test particles
seed = 12345          # same seed = identical MC result; change it for a new sample
grid = 10             # compare_moments only: box cut into grid x grid square cells
```

Checks on reading (a failed check stops the run with a message naming the key):
- Exactly the sections and keys above: a missing or unknown key is an error.
- Switches are 0 or 1. `mesh_size > 0`, `0 <= zeta <= 1`, `T_wall > 0`.
- Both `gate1` and `gate2` present (the box has these two gates). Each Maxwellian has
  exactly `n >= 0`, `T > 0` and `V` with 3 numbers. At least one Maxwellian with n > 0
  over both gates (else "no inflow": the fractions would be 0/0).
- `particles` an integer >= 20 (the Monte Carlo runs 20 batches; fewer gives NaN), `grid` a
  positive integer; `seed` an integer. *(after review)*

## 5. What `run.py` does

Usage: `python run.py` reads `case.toml` next to `run.py`; `python run.py other.toml`
reads another file **[builder call: lets the user keep a few cases side by side]**.

1. Read and check the file → `mesh_size`, `zeta`, `T_wall`, `gates` (the dict
   `run_model` takes: label → list of `{"n", "T", "V"}` with `V` a numpy array), MC
   settings, switches.
2. If any of results / moments / compare / compare_moments is on: `run_model(mesh_size,
   zeta, gates)` **once**; all outputs share this result.
3. If compare or compare_moments is on: `run_tpmc(det["panels"], zeta, gates,
   particles, seed=seed, T_wall=T_wall, grid=(grid, grid) if compare_moments else None)`
   **once**; both comparisons use it.
4. Per switched-on output, in the order of the file:
   - mesh: `build_box_mesh(mesh_size)`, drawn as `show_mesh.py` does
     (`show_mesh.plot_panels` + grey triangles).
   - results: the same table as `show_results.py` prints (inflow, pumped, out per gate;
     rate and fraction), and `show_results.plot_results(det)`.
   - moments: `moments_on_mesh(det, T_wall)`, the box-centre line as `show_moments.py`
     prints it (`moments(..., T_wall)`), and `show_moments.plot_moments(det, m)`. Before
     plotting, `run.py` sets `show_moments.T_WALL = T_wall`, so the temperature colours
     are centred on the wall temperature of the case (no edit of `show_moments.py`).
   - compare: `compare.print_comparison(det, mc)` and `show_results.plot_results(det, mc)`.
   - compare_moments: `cell_average(det, grid, grid, T_wall=T_wall)` against
     `mc["cells"]`, with `compare.print_moment_comparison` and
     `compare.plot_moment_comparison`.
   - Before the outputs, one header line describing the case (mesh size, zeta, T_wall,
     each gate's Maxwellians, MC settings when used).
5. `save = 0`: show the figures (`plt.show()` at the end). `save = 1`: create
   `results/YYYY-MM-DD_HHMMSS/` next to `run.py` (suffix `_2`, `_3`, ... if it exists),
   write a copy of the input file as `case.toml`, each figure as `<output>.png`
   (dpi 120), and everything printed as `summary.txt` (also still printed to the
   screen); figures are not shown **[builder call: same as the existing `--save`
   flags]**.

`run.py` keeps its pieces as small functions (`load_case`, `run_case`, ...) so tests can
call them; `run_case` returns the computed results (det, moments, mc, cell averages,
figures) for testing.

## 6. Tests (`tests/test_run.py`, new)
- `case.toml` loads. The tests edit a frozen copy, `tests/case_reference.toml`, which gives
  the same `gates` dict as `default_gates()`: editing `case.toml` never breaks the tests.
  *(after review)*
- A missing key, an unknown key, a switch value of 2, a `V` with 2 numbers: each a
  `ValueError` naming the key.
- Two Maxwellians in a gate → two components; an empty list → `[]` (open gate).
- `run_case` with results + moments on and `save = 1` into a temporary folder: the
  folder holds `case.toml`, `results.png`, `moments.png`, `summary.txt` (which contains
  the pumped fraction); fast (mesh 0.05).
- `T_wall` is passed through: with `T_wall = 600` the moments equal
  `moments_on_mesh(det, 600.0)`.
- compare + compare_moments on: `run_tpmc` called exactly once (counted by
  monkeypatching), with the case's `T_wall` and grid.
- All existing tests still pass, and `git diff` shows no change to existing files
  except `.gitignore`.

## 7. Left to the builder
- Exact wording of error messages and the header line.
- Figure sizes and titles: as the existing scripts make them.

Superseded 2026-12-08: T_wall is stored in the run_model result; moments, cell_average and plot_moments read it there (docs/plans/2026-12-08-t-wall-in-result.md).

Superseded 2026-12-08: T_wall may also be a table per segment (docs/specs/2026-12-08-wall-temperature-per-segment-design.md).
