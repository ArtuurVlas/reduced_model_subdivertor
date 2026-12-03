# 2D Free-Molecular Radiosity Box (v1) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Deterministic radiosity model of steady free-molecular D2 flow in a 0.5 m x 0.5 m extruded box (two drifting-Maxwellian gates on top, pump on the bottom), checked against analytic results and an independent test-particle Monte Carlo.

**Architecture:** Plain functions in small modules. `mesh.py` gets boundary panels from gmsh as numpy arrays; `viewfactors.py` builds the crossed-string matrix; `gatesource.py` turns the gate Maxwellians into an angular emission law H(alpha) and adapted view factors; `solver.py` solves (I - D F^T) N = D Y. `tpmc.py` is an independent Monte Carlo; `compare.py` puts both side by side.

**Tech Stack:** Python 3.13 (WinPython), numpy, scipy (only where simpler), gmsh 4.15.2 Python API, matplotlib, pytest.

**Spec:** `docs/superpowers/specs/2026-12-03-radiosity-box-design.md` (physics: `derivation.md`, incl. section "Gate source in 2D for drifting Maxwellians").

## Global Constraints

- Interpreter: `PY="/c/Workdir/Programs/WinPython 3.13/WPy64-313130/python/python.exe"`; run tests with `"$PY" -m pytest` from the project root.
- Packages: numpy, scipy, gmsh, matplotlib, pytest only. scipy only where it keeps things simpler.
- No classes unless really needed. Panels are a plain dict of numpy arrays.
- SI units everywhere; every docstring states units. 2D rates are per metre of depth: N, Y, Gamma, A in s^-1 m^-1; fluxes J, Phi, gamma in m^-2 s^-1.
- Constants: k_B = 1.380649e-23 J/K, u = 1.66053906892e-27 kg, m_D2 = 2 x 2.014 u.
- Short comments naming the `derivation.md` step/equation each block implements. Don't over-comment.
- `tpmc.py` must not import `viewfactors`, `solver`, or the H/F̃ parts of `gatesource` (independent check). It may use the panel dict for tallying and `gatesource.inflow_per_length` for gate weights (that formula is checked against brute force in Task 3).
- Workflow: after each task, all tests pass, commit, give the user a short summary, then STOP and wait for the user's OK.

## Review Focus

1. Drift pointing out of the box (inward half almost empty): gamma tiny but positive, no NaN/overflow anywhere → test in Task 3.
2. Strong drift (speed ratio ~3): H(alpha) sharply peaked; closure of F̃ must still hold → test in Task 4.
3. A gate with zero inflow (n = 0): contributes nothing, no division by zero in the H normalisation → test in Task 4.
4. Mesh size that doesn't divide the side lengths (e.g. 0.035 m): gate edges must still be element boundaries → test in Task 1.
5. Pump with zeta = 1 (perfect pump): solve and conservation still fine → test in Task 5.

---

### Task 1: Constants, mesh and test setup

**Files:**
- Create: `constants.py`, `mesh.py`, `pytest.ini`, `tests/test_mesh.py`

**Interfaces:**
- Produces:
  - `constants.K_B`, `constants.AMU`, `constants.M_D2` (floats, SI).
  - `mesh.panels_from_segments(p0, p1, label) -> dict`: p0, p1 (N,2) [m], label (N,) str. Returns dict with keys `p0, p1` (N,2), `length` (N,) [m], `tangent` (N,2) = (p1-p0)/length, `normal` (N,2) = (-t_y, t_x) (left normal; inward when the boundary runs counter-clockwise), `label` (N,) str, `s0, s1` (N,) [m] cumulative arc length at start/end of each panel in the given order.
  - `mesh.build_box_panels(mesh_size=0.01, width=0.5, height=0.5, gate1=(0.0, 0.15), gate2=(0.35, 0.5)) -> dict` (same keys). Labels `"wall"`, `"pump"`, `"gate1"`, `"gate2"`. Pump = full bottom. Panels ordered counter-clockwise starting at the origin (bottom, right, top right-to-left, left top-to-bottom), so `s0[0] = 0` and `s1[-1]` = perimeter.

- [ ] **Step 1: Write `pytest.ini`** registering marker `slow` and `addopts = -m "not slow"`.

- [ ] **Step 2: Write the failing tests** in `tests/test_mesh.py`

```python
def test_label_lengths():          # build_box_panels(0.01)
    # sum length: pump 0.5, gate1 0.15, gate2 0.15, wall 1.2, total 2.0 (rtol 1e-12)
def test_labels_in_right_place():
    # pump: y == 0 for both ends; gate1: y == 0.5 and 0 <= x <= 0.15;
    # gate2: y == 0.5 and 0.35 <= x <= 0.5 (atol 1e-12)
def test_normals_inward_and_ccw():
    # dot(normal, (0.25,0.25) - midpoint) > 0 for all panels;
    # normal == (-tangent_y, tangent_x)
def test_arc_length_ordering():
    # s0[0] == 0, s1[-1] == 2.0, s1[:-1] == s0[1:], all within 1e-12
def test_mesh_size_controls_panels():
    # max(length) <= 1.05*mesh_size for 0.05 and 0.01; more panels at 0.01
def test_uneven_mesh_size_keeps_gate_edges():   # Review Focus 4
    # mesh_size=0.035: gate1 total length 0.15, gate2 0.15, no panel spans x=0.15 or 0.35
def test_panels_from_segments_single():
    # p0=(0,0), p1=(0.3,0): length 0.3, tangent (1,0), normal (0,1), s0 0, s1 0.3
```

- [ ] **Step 3: Run** `"$PY" -m pytest tests/test_mesh.py -v`. Expected: FAIL (ModuleNotFoundError: mesh).

- [ ] **Step 4: Implement** `constants.py` and `mesh.py`. gmsh: `initialize()` with `General.Terminal = 0`, add the 6 corner/gate-edge points with the mesh size, 6 lines going counter-clockwise (bottom, right, gate2, top wall, gate1, left), physical groups per label, `mesh.generate(1)`, read the 2-node line elements per physical group (`getEntitiesForPhysicalGroup`, `mesh.getElements`, `mesh.getNodes`), `finalize()` in a `finally`. Flip any element whose left normal does not point inward, then sort by arc position along the counter-clockwise boundary and pass to `panels_from_segments`.

- [ ] **Step 5: Run** `"$PY" -m pytest tests/test_mesh.py -v`. Expected: all PASS.

- [ ] **Step 6: Commit** `git add constants.py mesh.py pytest.ini tests/test_mesh.py && git commit -m "Add gmsh box panels"`. Summary to user, STOP.

---

### Task 2: View factors

**Files:**
- Create: `viewfactors.py`, `tests/test_viewfactors.py`

**Interfaces:**
- Consumes: `mesh.panels_from_segments`, `mesh.build_box_panels`.
- Produces: `viewfactors.view_factor_matrix(panels) -> F` (N,N) [-], `F[i, j]` = from panel i to panel j (derivation.md's F_ij; its F_ji is j -> i). Zero for panels on the same straight line (geometric collinearity test, tolerance 1e-12 m), including i == j.

- [ ] **Step 1: Write the failing tests**

```python
def test_perpendicular_plates():
    # horizontal (0,0)->(0.3,0), vertical (0,0.2)->(0,0) (ccw around the quadrant)
    # F[horizontal, vertical] == (1 + h/w - sqrt(1+(h/w)**2))/2, w=0.3, h=0.2, rtol 1e-12
def test_parallel_plates():
    # bottom (0,0)->(0.5,0), top (0.5,0.2)->(0,0.2)
    # F[bottom, top] == sqrt(1+(h/w)**2) - h/w, w=0.5, h=0.2, rtol 1e-12
def test_box_reciprocity():   # L_i F[i,j] == L_j F[j,i], atol 1e-14
def test_box_closure():       # F.sum(axis=1) == 1, atol 1e-12 (gates included)
def test_collinear_zero():    # every pair of top panels (gate1, wall, gate2) has F == 0; F >= 0
```

- [ ] **Step 2: Run** `"$PY" -m pytest tests/test_viewfactors.py -v`. Expected: FAIL (ModuleNotFoundError).

- [ ] **Step 3: Implement** with the crossed-string rule for ccw panels, a = p0_i, b = p1_i, c = p0_j, d = p1_j (vectorised with numpy broadcasting):

```
F[i, j] = (|ac| + |bd| - |bc| - |ad|) / (2 L_i)
```

- [ ] **Step 4: Run** the tests again. Expected: all PASS.

- [ ] **Step 5: Commit** `"Add crossed-string view factors"`. Summary, STOP.

---

### Task 3: Gate Maxwellian: G(alpha), gamma, emission law H(alpha)

**Files:**
- Create: `gatesource.py`, `tests/test_gatesource.py`

**Interfaces:**
- Consumes: `constants.M_D2`, `constants.K_B`.
- Produces (a component is a dict `{"n": float [m^-3], "T": float [K], "V": (3,) [m/s]}`; normal/tangent are the gate's unit 2D vectors):
  - `G_alpha(alpha, comp, normal, tangent) -> ndarray` [m^-2 s^-1 rad^-1]: derivation.md "Gate source in 2D", item 2, with a = U . (cos(alpha) normal + sin(alpha) tangent), U = (V_x, V_y).
  - `inflow_per_length(comp, normal) -> float` gamma [m^-2 s^-1], item 3.
  - `emission_cdf(components, normal, tangent, n_alpha=4001) -> (alpha, H)`: uniform alpha grid on [-pi/2, pi/2]; H = cumulative integral (`scipy.integrate.cumulative_trapezoid`, initial 0) of sum_k cos(alpha) G_k, divided by sum_k gamma_k (analytic). If sum gamma == 0, return H = zeros.
  - `default_gates() -> dict`: `{"gate1": [{"n": 1e19, "T": 300.0, "V": (0,0,0)}], "gate2": [same]}`.

- [ ] **Step 1: Write the failing tests** (top-gate frame: normal (0,-1), tangent (-1,0); T = 300 K; vth = sqrt(2 k T / m))

```python
def test_G_matches_bruteforce():
    # V = (0.7*vth, -1.3*vth, 0) and (2*vth, 0.5*vth, 0); 7 alphas in (-pi/2, pi/2):
    # G_alpha == quad(w**2 * n*(beta/pi)*exp(-beta*|w e - U|**2), 0, inf), rtol 1e-8
def test_gamma_matches_angular_integral():
    # U_n = +1.3 vth, -0.8 vth, and pure tangential: quad(cos*G) == inflow_per_length, rtol 1e-8
def test_rest_is_cosine_law():
    # V = 0: G constant over alpha; gamma == n*vbar/4, vbar = sqrt(8 k T/(pi m)), rtol 1e-12
def test_Vz_does_not_matter():
    # G and gamma identical for V=(a,b,0) and V=(a,b,3000)
def test_cdf_rest_matches_sine_law():
    # V = 0: H == (1 + sin(alpha))/2, atol 1e-6; H[0] == 0, H[-1] == 1 (atol 1e-6)
def test_cdf_sum_of_maxwellians():
    # two components (n1,T1,V1),(n2,T2,V2): H == (g1*H1 + g2*H2)/(g1+g2), atol 1e-9
def test_outward_drift_is_finite():   # Review Focus 1
    # V = (0, +3000, 0) (outward for the top gate): gamma > 0 and finite,
    # G finite and >= 0, H finite, monotone non-decreasing, H[-1] == 1 (atol 1e-6)
```

- [ ] **Step 2: Run** `"$PY" -m pytest tests/test_gatesource.py -v`. Expected: FAIL (ModuleNotFoundError).

- [ ] **Step 3: Implement** the four functions; use `scipy.special.erfc`. Keep the exponent in the form `exp(-beta*(U^2 - a^2))` (never positive), so nothing overflows.

- [ ] **Step 4: Run** the tests again. Expected: all PASS.

- [ ] **Step 5: Commit** `"Add drifting-Maxwellian gate emission law"`. Summary, STOP.

---

### Task 4: Adapted gate view factors and source Y

**Files:**
- Modify: `gatesource.py`, `tests/test_gatesource.py`

**Interfaces:**
- Consumes: Task 1 panels, Task 2 `view_factor_matrix` (tests only), Task 3 functions.
- Produces:
  - `gate_view_factors(panels, gate_label, alpha, H, n_gauss=16) -> Ftilde` (N,) [-]: derivation.md item 4, F̃_gi = (1/L_g) sum over gate panels of Gauss-Legendre (`numpy.polynomial.legendre.leggauss`) over s of |H(alpha_2(s)) - H(alpha_1(s))|, with alpha = atan2((p - s).t_g, (p - s).n_g) for each end point p of panel i, H by `numpy.interp`. Zero for panels collinear with the gate.
  - `gate_arrival_rates(panels, gates, n_gauss=16, n_alpha=4001) -> (Y, Gamma)`: Y (N,) [s^-1 m^-1]; Gamma dict label -> L_g * sum_k gamma_k [s^-1 m^-1]. `gates` as `default_gates()`. Gate normal/tangent taken from its first panel.

- [ ] **Step 1: Write the failing tests** (box from `build_box_panels(0.02)`)

```python
def test_gate_closure():
    # for gate1, gate2 at V=0 and at V=(600,-600,300): Ftilde.sum() == 1, atol 1e-6
def test_rest_equals_crossed_string():
    # V = 0: Ftilde == sum_{j in gate} L_j F[j, :] / L_g, atol 1e-6
def test_tangential_drift_mirror():
    # both gates same component; Y_right_wall(V=(+500,0,0)) == Y_left_wall(V=(-500,0,0)), rtol 1e-6
    # and for V=(+500,0,0): Y on right wall > Y on left wall
def test_Y_sums_to_inflow():
    # Y.sum() == Gamma["gate1"] + Gamma["gate2"], rtol 1e-6, drifting case
def test_strong_drift_closure():      # Review Focus 2
    # V = (3*vth, -3*vth, 0): Ftilde.sum() == 1, atol 1e-4 (raise n_alpha/n_gauss if needed)
def test_zero_gate_contributes_nothing():   # Review Focus 3
    # gate2 n = 0: Gamma["gate2"] == 0, Y finite and equal to the gate1-only Y
```

- [ ] **Step 2: Run** `"$PY" -m pytest tests/test_gatesource.py -v`. Expected: new tests FAIL (AttributeError).

- [ ] **Step 3: Implement** the two functions.

- [ ] **Step 4: Run** the tests again. Expected: all PASS.

- [ ] **Step 5: Commit** `"Add adapted gate view factors and source"`. Summary, STOP.

---

### Task 5: Radiosity solver and outputs

**Files:**
- Create: `solver.py`, `tests/test_solver.py`

**Interfaces:**
- Consumes: Tasks 1, 2, 4.
- Produces:
  - `panel_zeta(panels, zeta_pump) -> ndarray` (N,): 0 wall, zeta_pump pump, 1 gates.
  - `solve_radiosity(F, Y, zeta) -> N` (N,) [s^-1 m^-1]: `numpy.linalg.solve` of (I - D F^T) N = D Y, D = diag(1 - zeta) (derivation Step 6).
  - `run_model(mesh_size=0.01, zeta_pump=0.3, gates=None) -> dict` (gates None → `default_gates()`). Keys: `panels`, `F`, `Y`, `zeta`, `emitted` = N, `arriving` = A = F^T N + Y, `J` = N/L, `Phi` = A/L [m^-2 s^-1], `inflow` (dict per gate), `pumped` = sum_pump zeta A, `leaving` (dict per gate, sum of A over its panels), `pumped_fraction`, `leaving_fraction` (dict); fractions relative to total inflow.

- [ ] **Step 1: Write the failing tests**

```python
def test_conservation():
    # pumped + sum(leaving) == sum(inflow), rtol 1e-10; V=0 and V=(600,-600,300)
def test_uniform_J_is_source_free_solution():
    # F = view_factor_matrix(build_box_panels(0.02)); N = length: F.T @ N == N, rtol 1e-12
def test_equilibrium_no_pump():
    # zeta_pump=0, default gates: J of wall and pump panels == n*vbar/4, rtol 1e-6;
    # sum(leaving) == sum(inflow)
def test_perfect_pump():              # Review Focus 5
    # zeta_pump=1: finite N, conservation rtol 1e-10, 0 < pumped_fraction < 1
def test_mesh_refinement():
    # pumped_fraction f at mesh 0.04, 0.02, 0.01, 0.005:
    # |f(0.005) - f(0.01)| < |f(0.02) - f(0.04)|
```

- [ ] **Step 2: Run** `"$PY" -m pytest tests/test_solver.py -v`. Expected: FAIL (ModuleNotFoundError).

- [ ] **Step 3: Implement** the three functions.

- [ ] **Step 4: Run** the full suite `"$PY" -m pytest -v`. Expected: all PASS.

- [ ] **Step 5: Commit** `"Add radiosity solver"`. Summary (incl. pumped and gate fractions for the default case), STOP.

---

### Task 6: TPMC velocity samplers

**Files:**
- Create: `tpmc.py`, `tests/test_tpmc.py`

**Interfaces:**
- Consumes: `constants`.
- Produces (rng = `numpy.random.Generator`; velocities in the local frame of the emitting panel, [m/s]):
  - `sample_diffuse(rng, k, T) -> (v_n, v_t, v_z)`: v_n = sqrt(-ln(u)/beta), v_t, v_z ~ Normal(0, sqrt(1/(2 beta))). Code comment explains: this is the flux-weighted half-Maxwellian; its projected in-plane direction atan2(v_t, v_n) has density cos(alpha)/2 (sin alpha uniform), the 2D projection of the 3D cosine law.
  - `sample_gate_inflow(rng, k, T, U_n, U_t, V_z) -> (v_n, v_t, v_z)`: v_n > 0 from p(v_n) ∝ v_n exp(-beta (v_n - U_n)^2) by exact rejection sampling (e.g. Garcia & Wagner, J. Comput. Phys. 217 (2006) 693); v_t ~ Normal(U_t, ...), v_z ~ Normal(V_z, ...).

- [ ] **Step 1: Write the failing tests** (seed 1, k = 200000, T = 300 K)

```python
def test_diffuse_projected_cosine_law():
    # sin(atan2(v_t, v_n)) ~ Uniform(-1,1): scipy.stats.kstest p > 0.01
def test_diffuse_normal_mean():
    # mean v_n == sqrt(pi/(4 beta)) within 4 standard errors
def test_gate_vn_mean():
    # s = sqrt(beta) U_n in {-2, 0, 1, 3}: mean v_n equals
    # quad(v**2 e^{-beta(v-U_n)^2}) / quad(v e^{-beta(v-U_n)^2}) within 4 standard errors; all v_n > 0
def test_gate_angles_match_emission_law():
    # V=(600,-600,300) top-gate frame: empirical CDF of atan2(v_t, v_n) vs
    # gatesource.emission_cdf: kstest p > 0.01 (test-only import; tpmc itself stays independent)
```

- [ ] **Step 2: Run** `"$PY" -m pytest tests/test_tpmc.py -v`. Expected: FAIL (ModuleNotFoundError).

- [ ] **Step 3: Implement** both samplers.

- [ ] **Step 4: Run** the tests again. Expected: all PASS.

- [ ] **Step 5: Commit** `"Add TPMC samplers"`. Summary, STOP.

---

### Task 7: TPMC transport and tallies

**Files:**
- Modify: `tpmc.py`, `tests/test_tpmc.py`

**Interfaces:**
- Consumes: Task 1 panels (geometry for tallies; box size from max of p0/p1), Task 3 `inflow_per_length`, Task 6 samplers.
- Produces: `run_tpmc(panels, zeta_pump=0.3, gates=None, n_particles=200_000, n_batches=20, seed=12345, max_flights=100_000) -> dict` with keys `pumped_fraction`, `pumped_fraction_err`, `leaving_fraction`, `leaving_fraction_err` (dicts per gate), `arriving`, `arriving_err`, `emitted`, `emitted_err` ((N,) arrays, [s^-1 m^-1], scaled by total inflow), `inflow` (dict per gate). Errors = std of batch means / sqrt(n_batches) [builder call: batches avoid storing per-particle per-panel counts].

- [ ] **Step 1: Write the failing tests** (`build_box_panels(0.05)`, n_particles 20000, n_batches 10)

```python
def test_every_particle_ends():
    # pumped_fraction + sum(leaving_fraction) == 1 (exact to 1e-12)
def test_gate_arrivals_are_leaving():
    # sum of arriving over gate panels == sum(leaving) * total inflow (rtol 1e-12); emitted on gates == 0
def test_no_pump_everything_leaves():
    # zeta_pump = 0: pumped_fraction == 0
def test_reproducible():
    # same seed -> identical results
```

- [ ] **Step 2: Run** `"$PY" -m pytest tests/test_tpmc.py -v`. Expected: new tests FAIL.

- [ ] **Step 3: Implement** `run_tpmc`, vectorised over the live particles of a batch (one flight per numpy step). Per flight: the nearest side the direction moves toward (only sides with d·outward > 0, so the start side is never hit again); hit arc coordinate s (bottom x; right W + y; top W + H + (W - x); left 2W + H + (H - y)); panel index by `numpy.searchsorted(panels["s0"], s, side="right") - 1`. Gate: tally leave. Pump: absorb with probability zeta. Otherwise re-emit with `sample_diffuse` in the hit panel's frame. Start: gate by Gamma weight, component by gamma weight, uniform position along the gate, `sample_gate_inflow`.

- [ ] **Step 4: Run** the tests again. Expected: all PASS.

- [ ] **Step 5: Commit** `"Add TPMC transport and tallies"`. Summary, STOP.

---

### Task 8: Comparison script and slow agreement test

**Files:**
- Create: `compare.py`, `tests/test_compare.py`

**Interfaces:**
- Consumes: `solver.run_model`, `tpmc.run_tpmc`.
- Produces: `compare.compare_case(mesh_size, zeta_pump, gates, n_particles, seed) -> (det, mc)`; `compare.main()` runs two cases (default gates; drifting V = (600, -600, 300) m/s at both gates), prints pumped and gate fractions (deterministic, MC ± sigma), plots arriving and emitted flux Phi, J [m^-2 s^-1] vs panel mid arc length (deterministic line, MC points with error bars), saves `compare_<case>.png`.

- [ ] **Step 1: Write the failing slow test**

```python
@pytest.mark.slow
@pytest.mark.parametrize("V", [(0, 0, 0), (600, -600, 300)])
def test_deterministic_matches_tpmc(V):
    # mesh 0.01, zeta 0.3, n_particles 200000:
    # |pumped_fraction det - mc| < 3 sigma; same for each gate's leaving fraction;
    # per panel |arriving det - mc| < 4 sigma
```

- [ ] **Step 2: Run** `"$PY" -m pytest -m slow -v`. Expected: FAIL (ModuleNotFoundError).

- [ ] **Step 3: Implement** `compare.py` (keep the plot simple: two panels per case, axis labels with units).

- [ ] **Step 4: Run** `"$PY" -m pytest -m slow -v` and `"$PY" -m pytest -v`. Expected: all PASS. Run `"$PY" compare.py` and check that the printed table and the PNGs look right.

- [ ] **Step 5: Commit** `"Add deterministic vs TPMC comparison"`. Summary with the comparison table, STOP.
