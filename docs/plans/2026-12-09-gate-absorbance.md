# Gate absorbance Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Each gate gets an absorbance α in [0, 1] (default 1). A fraction α of the gas reaching the gate leaves; the rest is re-emitted diffusely at T_gate. This works in the deterministic model, its moments, the Monte Carlo and the case file.

**Architecture:** A gate becomes a panel with capture probability ζ = α, the same rule the pump already uses, so the radiosity solve does not change. Two new functions in `radiosity/gatesource.py` complete and check the absorbances and work out T_gate. `panel_temperatures` puts T_gate on the gate panels. The moments then treat gate re-emission like a wall's, and the Monte Carlo re-emits non-leaving gate hits with the wall code.

**Tech Stack:** Python 3.13 (WinPython), numpy, pytest. `PY="/c/Workdir/Programs/WinPython 3.13/WPy64-313130/python/python.exe"` (Git Bash; quote it).

**Spec:** docs/specs/2026-12-09-gate-absorbance-design.md

## Global Constraints

- α per gate, in [0, 1], default 1. With every α = 1 (or the keys absent), every result is unchanged: Y, N, fluxes and moments bit-identical; the Monte Carlo with the same seed bit-identical.
- Gate capture probability ζ_gate = α_g. Leaving rate of gate g = α_g × (arrivals on g). inflow = leaving + pumped.
- T_gate = Σ_k γ_k T_k / Σ_k γ_k over the gate's components, with γ_k = `inflow_per_length(c, gate normal)` (flux weights, not n). `T_reflect` overrides it. α < 1 without inflow and without `T_reflect` is an error. With α = 1, T_gate is NaN and is not checked.
- No sink (every α = 0 and ζ_pump = 0) raises ValueError starting "no sink".
- The docs say that α < 1 assumes the inflow fed in is fresh gas only, and that SOLPS's total inward flux pairs with α = 1.
- Comments few and short (user preference).

## Review Focus

1. Mixed gates (gate1 α = 0.5, gate2 α = 1): conservation, and det vs MC agreement, with one partly reflecting gate next to a perfect absorber. Tests in Task 1 and Task 3.
2. An open gate (no inflow) with α < 1 and `T_reflect`: it re-emits what reaches it at T_reflect, in both models. Tests in Task 1 and Task 3.
3. Drifting components: T_gate is weighted by inward flux, not by n. A component drifting outward weighs less than its n suggests. Test in Task 1.
4. NaN T on α = 1 gate panels must not leak into moments when another gate has α < 1. Test in Task 2.
5. `absorbance = 0` or `1` written as TOML integers is accepted. Test in Task 4.

---

### Task 1: Absorbance in the deterministic flux solve

**Files:**
- Modify: `radiosity/gatesource.py` (two new functions)
- Modify: `radiosity/walls.py` (`panel_temperatures`, module docstring)
- Modify: `radiosity/solver.py` (`panel_zeta`, `run_model`)
- Modify: `derivation.md` (gate part: ζ = α, re-emission at T_gate, T_gate rule, double-counting note)
- Test: `tests/test_solver.py`, `tests/test_gatesource.py`, `tests/test_walls.py`

**Interfaces:**
- Produces:
  - `complete_absorbance(panels, absorbance, zeta_pump) -> dict[str, float]`, in `gatesource.py`. Every gate label on the panels maps to α, with default 1.0. It raises ValueError when a label is not a gate on the panels, when a value is not a finite number in [0, 1], or when there is no sink (message starts with "no sink").
  - `gate_temperatures(panels, gates, absorbance, T_reflect=None) -> dict[str, float]`, in `gatesource.py`. `gates` is the completed dict and `absorbance` the completed dict. T_gate is NaN where α = 1. It raises ValueError for an unknown label in T_reflect, for a T_reflect value that is not finite and > 0, and for α < 1 with zero total γ and no T_reflect (the message names the gate and says to give T_reflect).
  - `panel_temperatures(panels, T_wall, T_gate=None) -> (T_seg, T_panel)`: gate panels of gate g get `T_gate[g]`. When T_gate is None or a gate is missing, they get NaN, as now.
  - `panel_zeta(panels, zeta_pump, absorbance=None)`: gate panels get `absorbance[label]` (default 1).
  - `run_model(mesh_size=0.01, zeta_pump=0.3, gates=None, T_wall=300.0, geometry=None, absorbance=None, T_reflect=None)`: the result gains `"absorbance"` and `"T_gate"` (complete dicts). `"T_panel"` carries T_gate on gate panels. `"leaving"[g] = (zeta * A)[gate g panels].sum()`.

- [ ] **Step 1: Write the failing tests**

In `tests/test_solver.py`:
```python
def test_absorbance_one_is_unchanged():
    a = run_model(0.05)
    b = run_model(0.05, absorbance={"gate1": 1.0, "gate2": 1})
    for k in ("Y", "emitted", "arriving", "J", "Phi"):
        assert np.array_equal(a[k], b[k])
    assert a["pumped"] == b["pumped"] and a["leaving"] == b["leaving"]
    assert b["absorbance"] == {"gate1": 1.0, "gate2": 1.0}
    assert all(np.isnan(t) for t in b["T_gate"].values())

def test_reflecting_gates_everything_pumped():
    r = run_model(0.05, 0.3, absorbance={"gate1": 0.0, "gate2": 0.0})
    assert r["pumped_fraction"] == pytest.approx(1.0, abs=1e-10)
    assert all(abs(v) < 1e-10 for v in r["leaving_fraction"].values())

@pytest.mark.parametrize("absorbance", [{"gate1": 0.5}, {"gate1": 0.5, "gate2": 0.2}])
def test_conservation_with_absorbance(absorbance):
    r = run_model(0.05, 0.3, absorbance=absorbance)
    _balance(r)          # existing helper: inflow = pumped + leaving

def test_open_gate_reflects_at_T_reflect():
    g = {"gate1": [{"n": 1e19, "T": 300.0, "V": np.zeros(3)}], "gate2": []}
    r = run_model(0.05, 0.3, g, absorbance={"gate2": 0.4}, T_reflect={"gate2": 500.0})
    _balance(r)
    assert r["T_gate"]["gate2"] == 500.0
    assert np.all(r["T_panel"][r["panels"]["label"] == "gate2"] == 500.0)
    assert r["emitted"][r["panels"]["label"] == "gate2"].sum() > 0

def test_no_sink_raises():
    with pytest.raises(ValueError, match="no sink"):
        run_model(0.05, 0.0, absorbance={"gate1": 0.0, "gate2": 0.0})

@pytest.mark.parametrize("bad", [{"gate1": -0.1}, {"gate1": 1.5}, {"gate1": float("nan")}, {"gate3": 0.5}])
def test_bad_absorbance_raises(bad):
    with pytest.raises(ValueError):
        run_model(0.05, absorbance=bad)
```
In `tests/test_gatesource.py`:
```python
def test_gate_T_is_inflow_weighted():
    p = build_box_panels(0.05)
    n_g = p["normal"][p["label"] == "gate1"][0]
    c1 = {"n": 1e19, "T": 300.0, "V": 500.0 * np.append(n_g, 0)}     # drifting inward
    c2 = {"n": 1e19, "T": 900.0, "V": -500.0 * np.append(n_g, 0)}    # drifting outward
    gates = complete_gates(p, {"gate1": [c1, c2]})
    a = complete_absorbance(p, {"gate1": 0.5}, 0.3)
    T = gate_temperatures(p, gates, a)
    g1, g2 = inflow_per_length(c1, n_g), inflow_per_length(c2, n_g)
    assert T["gate1"] == pytest.approx((g1 * 300 + g2 * 900) / (g1 + g2), rel=1e-12)
    assert T["gate1"] < 600.0          # n-weighting would give 600
    assert np.isnan(T["gate2"])

def test_gate_T_reflect_overrides_and_is_required():
    p = build_box_panels(0.05)
    gates = complete_gates(p, {"gate1": [{"n": 1e19, "T": 300.0, "V": np.zeros(3)}]})
    a = complete_absorbance(p, {"gate1": 0.5, "gate2": 0.5}, 0.3)
    with pytest.raises(ValueError, match="gate2.*T_reflect"):
        gate_temperatures(p, gates, a)
    T = gate_temperatures(p, gates, a, {"gate1": 700.0, "gate2": 400.0})
    assert T == {"gate1": 700.0, "gate2": 400.0}
    with pytest.raises(ValueError):
        gate_temperatures(p, gates, a, {"gate2": -1.0})
```
In `tests/test_walls.py`:
```python
def test_gate_panels_take_T_gate(box):
    _, T = panel_temperatures(box, 300.0, {"gate1": 450.0, "gate2": np.nan})
    assert np.all(T[box["label"] == "gate1"] == 450.0)
    assert np.all(np.isnan(T[box["label"] == "gate2"]))
```

- [ ] **Step 2: Run them to see them fail**

Run: `"$PY" -m pytest tests/test_solver.py tests/test_gatesource.py tests/test_walls.py -q`
Expected: FAIL. ImportError for `complete_absorbance` / `gate_temperatures`, TypeError for the `absorbance` keyword.

- [ ] **Step 3: Implement the interfaces above**

The no-sink test is `zeta_pump == 0 and all(a == 0 for a in absorbance.values())`. γ_k uses the gate's first panel normal, as `gate_arrival_rates` does. `run_model` calls `complete_absorbance` → `gate_temperatures` → `panel_temperatures(panels, T_wall, T_gate)`. Update the `panel_zeta` docstring and the `walls.py` module docstring: gate panels now carry T_gate.

In `derivation.md`, add a short paragraph at the gate source / Step 6:
- ζ on gate panels = α;
- re-emission is diffuse at T_gate, with the T_gate rule;
- α < 1 assumes the inflow is fresh gas only, and SOLPS's total inward flux pairs with α = 1.

- [ ] **Step 4: Run the tests and the fast suite**

Run: `"$PY" -m pytest -q -m "not slow"`
Expected: all pass (273 + the new ones).

- [ ] **Step 5: Commit**

```bash
git add radiosity/gatesource.py radiosity/walls.py radiosity/solver.py derivation.md tests/test_solver.py tests/test_gatesource.py tests/test_walls.py
git commit -m "Gate absorbance in the deterministic solve: gates capture alpha, re-emit at T_gate"
```

---

### Task 2: Moments include gate re-emission

**Files:**
- Modify: `radiosity/moments.py` (`wall_moments`)
- Test: `tests/test_moments.py`

**Interfaces:**
- Consumes: `run_model(..., absorbance=, T_reflect=)` and its `"T_panel"` from Task 1.
- Produces: `wall_moments(points, panels, J, T_wall, pieces=None)` with the same signature. It keeps every visible piece whose panel has `J != 0`, gate panels included, instead of skipping gate panels. A gate with α = 1 has N = 0 exactly (row of D is 0), so its NaN T never enters.

- [ ] **Step 1: Write the failing tests**

```python
def test_reflecting_gates_uniform_equilibrium():
    # no pump, gates alpha = 0.5 at rest at T_wall with n_in: uniform n = n_in / alpha
    g = {"n": 1e19, "T": 300.0, "V": np.zeros(3)}
    r = run_model(0.02, 0.0, {"gate1": [g], "gate2": [dict(g)]}, T_wall=300.0,
                  absorbance={"gate1": 0.5, "gate2": 0.5})
    m = moments(INSIDE, r)
    assert np.allclose(m["n"], 2e19, rtol=1e-6, atol=0)
    assert np.allclose(m["T"], 300.0, rtol=1e-8, atol=0)
    assert np.allclose(m["u"], 0.0, atol=1e-6 * np.sqrt(K_B * 300 / M_D2))

def test_mixed_absorbance_moments_finite():
    r = run_model(0.05, 0.3, absorbance={"gate1": 1.0, "gate2": 0.3})
    mesh = moments_on_mesh(r)
    for k in ("n", "T", "p"):
        assert np.all(np.isfinite(mesh[k]))
```
(Import `K_B`, `M_D2` from `radiosity.constants` if the file does not yet.)

- [ ] **Step 2: Run them to see them fail**

Run: `"$PY" -m pytest tests/test_moments.py -q -k "reflecting_gates or mixed_absorbance"`
Expected: `test_reflecting_gates_uniform_equilibrium` FAILS (n about 1.5e19: the re-emitted gate gas is missing). The finite test may already pass.

- [ ] **Step 3: Change the piece filter in `wall_moments`** from "panel is not a gate" to "panel J != 0". Update its docstring ("gate panels ignored" becomes "gate panels count with their re-emitted J").

- [ ] **Step 4: Run the moments tests and the fast suite**

Run: `"$PY" -m pytest -q -m "not slow"`
Expected: all pass; the existing moment tests (α = 1) are unchanged.

- [ ] **Step 5: Commit**

```bash
git add radiosity/moments.py tests/test_moments.py
git commit -m "Moments: gas re-emitted by partly absorbing gates"
```

---

### Task 3: Monte Carlo and compare

**Files:**
- Modify: `montecarlo/tpmc.py` (`run_tpmc`, `_run_batch`)
- Modify: `compare.py` (`compare_case`, `compare_moments`: pass-through)
- Test: `tests/test_tpmc.py`, `tests/test_compare.py`, `tests/test_compare_moments.py`

**Interfaces:**
- Consumes: `complete_absorbance`, `gate_temperatures`, `panel_temperatures(..., T_gate)` from Task 1.
- Produces:
  - `run_tpmc(panels, zeta_pump=0.3, gates=None, ..., absorbance=None, T_reflect=None)` (new keywords at the end). The result gains `"absorbance"` and `"T_gate"`.
  - `compare_case(..., absorbance=None, T_reflect=None)` and `compare_moments(..., absorbance=None, T_reflect=None)` pass both to both models.

- [ ] **Step 1: Record the current MC output, then write the failing tests**

Before changing tpmc.py, run `run_tpmc(build_box_panels(0.05), 0.3, n_particles=20_000, n_batches=20, seed=1)` and copy its `pumped_fraction` and `leaving_fraction["gate1"]` (repr, full precision) into the test below.
```python
def test_absorbance_one_same_random_stream():
    p = build_box_panels(0.05)
    r = run_tpmc(p, 0.3, n_particles=20_000, n_batches=20, seed=1,
                 absorbance={"gate1": 1, "gate2": 1})
    assert r["pumped_fraction"] == PUMPED_SEED1          # recorded before the change
    assert r["leaving_fraction"]["gate1"] == LEAVING1_SEED1

def test_reflecting_gates_everything_pumped_mc():
    r = run_tpmc(build_box_panels(0.05), 0.3, n_particles=4_000, seed=2,
                 absorbance={"gate1": 0.0, "gate2": 0.0})
    assert r["pumped_fraction"] == 1.0
    assert all(v == 0.0 for v in r["leaving_fraction"].values())

def test_no_sink_raises_mc():
    with pytest.raises(ValueError, match="no sink"):
        run_tpmc(build_box_panels(0.05), 0.0, n_particles=100,
                 absorbance={"gate1": 0.0, "gate2": 0.0})
```
In `tests/test_compare.py` (fractions within errors, as the existing agreement tests do):
```python
@pytest.mark.parametrize("absorbance, T_reflect, gates", [
    ({"gate1": 0.5}, None, None),                                   # mixed with gate2 = 1
    ({"gate2": 0.4}, {"gate2": 500.0},
     {"gate1": [{"n": 1e19, "T": 300.0, "V": np.zeros(3)}], "gate2": []}),   # open gate reflecting
])
def test_det_vs_mc_with_absorbance(absorbance, T_reflect, gates):
    det, mc = compare_case(0.05, 0.3, gates, 200_000, 12345,
                           absorbance=absorbance, T_reflect=T_reflect)
    _assert_panels_agree(det, mc)            # existing helper
```
In `tests/test_compare_moments.py`, a slow test: JT-60SA at mesh 0.01, ζ 0.3, T_wall 812, gates as in `case_jt60sa.toml`, `absorbance={"gate1": 0.5}`, grid 10. Use the existing `_assert_agree` (shift and scatter) and compare the pumped fraction within 4 MC errors. Mark it `@pytest.mark.slow`.

- [ ] **Step 2: Run them to see them fail**

Run: `"$PY" -m pytest tests/test_tpmc.py tests/test_compare.py -q -k "absorbance or reflecting or no_sink"`
Expected: FAIL with TypeError on the `absorbance` keyword.

- [ ] **Step 3: Implement**

In `run_tpmc`: call `complete_absorbance` (this gives the no-sink error) and `gate_temperatures`, then `panel_temperatures(panels, T_wall, T_gate)`. Pass `absorb = np.array([absorbance[g] for g in gate names])` to `_run_batch`.

In `_run_batch`, a gate hit leaves when `kind >= 0` and (α = 1, or a uniform draw < α). Everything else that is not caught is re-emitted by the existing diffuse code with `T_panel`. Random numbers are drawn only for gate hits with α < 1:
```python
gate = kind[i] >= 0
leave = gate.copy()
part = gate & (absorb[np.maximum(kind[i], 0)] < 1)
leave[part] = rng.random(part.sum()) < absorb[kind[i][part]]
```
Draw these after the pump draw, so the stream is unchanged when no gate has α < 1. `leaving` counts `leave`. `alive = ~leave & ~caught`.

`compare.py`: add the two keywords to both functions and pass them through. No CLI flag: case files carry them.

- [ ] **Step 4: Run the tests, the fast suite and the slow ones touched**

Run: `"$PY" -m pytest -q -m "not slow"`, then `"$PY" -m pytest -q -m slow tests/test_compare_moments.py`
Expected: all pass.

- [ ] **Step 5: Commit**

```bash
git add montecarlo/tpmc.py compare.py tests/test_tpmc.py tests/test_compare.py tests/test_compare_moments.py
git commit -m "Monte Carlo: gates leave with probability alpha, else re-emit at T_gate"
```

---

### Task 4: Case file and output

**Files:**
- Modify: `run.py` (`_schema`, `load_case`, `describe`, `run_case`)
- Test: `tests/test_run.py`

**Interfaces:**
- Consumes: `run_model(..., absorbance=, T_reflect=)` and `run_tpmc(..., absorbance=, T_reflect=)`.
- Produces: the case dict gains `"absorbance"` (dict: gates that give it, as float) and `"T_reflect"` (dict: gates that give it, as float). `run_case` passes both to both models.

- [ ] **Step 1: Write the failing tests** (with the existing helpers `_case`, `_set_gate` and `_edit` in `tests/test_run.py`)

```python
GATE = "maxwellians = [ { n = 1e19, T = 300.0, V = [0.0, 0.0, 0.0] } ]"

def _gates(g1_extra="", g2_extra="", g2_body=GATE):
    """BASE with both gate sections rewritten, plus extra lines per gate."""
    t = _set_gate(BASE, "gate1", GATE + "\n" + g1_extra)
    return _set_gate(t, "gate2", g2_body + "\n" + g2_extra)

def test_gate_absorbance_keys(tmp_path):
    case = _case(tmp_path, text=_gates("absorbance = 0\nT_reflect = 700", "absorbance = 1"))
    assert case["absorbance"] == {"gate1": 0.0, "gate2": 1.0}
    assert isinstance(case["absorbance"]["gate1"], float)
    assert case["T_reflect"] == {"gate1": 700.0}

def test_gate_absorbance_optional(tmp_path):
    case = _case(tmp_path)
    assert case["absorbance"] == {} and case["T_reflect"] == {}

@pytest.mark.parametrize("extra, msg", [
    ("absorbance = 1.2", "gate1.absorbance: must be between 0 and 1"),
    ("absorbance = 'x'", "gate1.absorbance: must be a finite number"),
    ("T_reflect = 0", "gate1.T_reflect: must be > 0"),
])
def test_gate_absorbance_errors(tmp_path, extra, msg):
    with pytest.raises(run.CaseError, match=re.escape(msg)):
        _case(tmp_path, text=_gates(extra))

def test_reflecting_gate_without_inflow_needs_T_reflect(tmp_path):
    with pytest.raises(run.CaseError, match="gate2.*T_reflect"):
        _case(tmp_path, text=_gates(g2_body="maxwellians = []", g2_extra="absorbance = 0.5"))

def test_no_sink_is_a_case_error(tmp_path):
    with pytest.raises(run.CaseError, match="no sink"):
        _case(tmp_path, text=_gates("absorbance = 0", "absorbance = 0"),
              edits=[("zeta = 0.3", "zeta = 0.0")])

def test_describe_and_run_show_absorbance(tmp_path, capsys):
    case = _case(tmp_path, on=("results",), text=_gates("absorbance = 0.5"))
    assert "gate1: absorbance 0.5" in run.describe(case)
    run_case(case)
    assert any(l.startswith("gate1: re-emitted at ") for l in capsys.readouterr().out.splitlines())
```

- [ ] **Step 2: Run them to see them fail**

Run: `"$PY" -m pytest tests/test_run.py -q -k "absorbance or T_reflect or no_sink"`
Expected: FAIL ("gate1.absorbance: unknown key").

- [ ] **Step 3: Implement**

- Schema: `absorbance` and `T_reflect` are optional "float" keys of a gate section. They join that gate's schema only when present in the file, as `model.geometry` does.
- Ranges: absorbance between 0 and 1; T_reflect > 0.
- After the gates are read:
  - a gate with absorbance < 1, no Maxwellian with n > 0, and no T_reflect gives `"{g}: absorbance < 1 needs T_reflect (no inflow to take T from)"`;
  - zeta == 0 with every gate's absorbance == 0 gives `"no sink: zeta = 0 and every gate has absorbance 0"`.
- `describe`: for each gate with absorbance < 1, the line `"{g}: absorbance {a:g}"`, plus `", re-emitted at {T:g} K"` when T_reflect is given.
- `run_case`: pass both to `run_model` and `run_tpmc`. Right after `run_model`, print `"{g}: re-emitted at {T:.4g} K"` for each gate with α < 1, from `det["T_gate"]`.
- Update the `load_case` docstring keys.

A saved run keeps the keys, because the case file is copied as read. No change is needed there.

- [ ] **Step 4: Run the full fast suite, then the slow suite**

Run: `"$PY" -m pytest -q -m "not slow"`, then `"$PY" -m pytest -q -m slow`
Expected: all pass.

- [ ] **Step 5: Commit**

```bash
git add run.py tests/test_run.py
git commit -m "Case file: absorbance and T_reflect per gate"
```
