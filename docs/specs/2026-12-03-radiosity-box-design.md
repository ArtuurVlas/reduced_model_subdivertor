# Design: 2D free-molecular radiosity model of a pumped box (version 1)

Date: 2026-12-03. Physics reference: `derivation.md` (step numbers below refer to it).
Items marked **[builder call]** were not decided by the user and may be changed.
Status: implemented on branch radiosity-v1 and merged (2026-12-03). Updated after
implementation and the final review to match the code; changes are marked *(as built)*.

## 1. Intent

A small, readable, deterministic model of steady free-molecular D2 flow in a 2D
(extruded) box: gas enters through two gates on top, is partly captured by a pump on
the bottom, and is re-emitted diffusely by the walls. It is the first step of a reduced
sub-divertor model (SOLPS geometry, collisions, mixtures later). The model must be
trustworthy: every module is checked against analytic results, and the whole model
against an independent test-particle Monte Carlo (TPMC).

The user guides direction and makes the physics decisions. Work proceeds one module at
a time with tests first; after each module: tests pass, short summary, stop for OK.

### Goals (version 1)
- Panels from gmsh, 2D view factors (crossed-string), gate source for a drifting
  Maxwellian (and sums of them), radiosity solve, outputs: pumped rate, rate returning
  through each gate, arriving and emitted flux per panel.
- Independent TPMC with the same geometry and physics, with error bars.
- `compare.py`: both side by side (printed and plotted).

### Non-goals (version 1)
- Density, pressure, temperature at interior points (open item in `derivation.md`;
  derive and show the user before implementing). Decided for that step: the same gmsh
  call also makes a 2D triangle mesh of the interior, conforming to the boundary panels
  (its boundary edges are the panels); moments are evaluated at its nodes and plotted
  on it. The interior mesh only sets where moments are evaluated, not their accuracy.
- Collisions, transients, D/D2 mixtures, SOLPS geometry, EIRENE comparison.
- Clausing channel benchmark (in `derivation.md` checks, not requested for v1).

### Anti-goals (would be a failure even if it "works")
- Changing the physics in `derivation.md` without asking.
- Building several modules at once, or code the user cannot read: no classes unless
  needed, no packages beyond numpy, scipy, gmsh, matplotlib, pytest.
- A TPMC that shares physics code with the deterministic model (it would no longer be
  an independent check). It may share the panel geometry for tallying only.

## 2. Constraints
- WinPython 3.13: `C:\Workdir\Programs\WinPython 3.13\WPy64-313130\python\python.exe`.
  numpy, scipy, matplotlib, pytest, gmsh 4.15.2 all import. scipy is allowed where it
  keeps things simple (e.g. `scipy.special.erfc`, quadrature helpers); do not reach for
  it when numpy is just as simple.
- SI units throughout; every docstring states units. Rates are **per metre of depth**
  (2D): N, Y, Gamma in s^-1 m^-1; fluxes J, Phi in m^-2 s^-1.
- Constants: k_B = 1.380649e-23 J/K, u = 1.66053906892e-27 kg, m_D2 = 2 x 2.014 u.

## 3. Geometry and parameters
- Box 0.5 m x 0.5 m, origin bottom-left.
- Bottom (y = 0): pump over the full width.
- Top (y = 0.5): gate1 x in [0, 0.15], solid wall [0.15, 0.35], gate2 [0.35, 0.5].
- Left, right: solid wall.
- Panels are the gmsh 1D mesh elements themselves; there is no separate
  discretisation. The only knob is the gmsh mesh size (default 0.01 m)
  **[builder call for the default]**. gmsh points at the gate edges, so no element
  straddles two labels.

Defaults (user-confirmed): T_wall = 300 K (drops out of all v1 outputs), zeta = 0.3.
Gate input: per gate, a list of drifting Maxwellians, each (n [m^-3], T [K],
V [m/s, 3-vector]). n is the density of the full Maxwellian **outside** the gate; only
its inward half (v . n > 0) enters (user-confirmed). Default per gate: one component,
n = 1e19 m^-3, T = 300 K, V = 0 **[builder call]**. All v1 outputs are linear in n.

## 4. Approaches considered (decided)

**Build order.** (A, chosen) deterministic modules first, each with its own analytic
tests, then TPMC, then compare. (B) TPMC first as reference: slow and noisy, analytic
tests are tighter. (C) rough end-to-end first: breaks the user's tests-pass-then-stop
rhythm.

**Gate source.** (chosen) "Adapted view factor": tabulate once the gate's cumulative
angular emission law H(alpha) from the distribution, then integrate along the gate
only (section 5.3). Earlier option, nested Gauss-Legendre quadrature over gate position
and direction: same result, less clear. Rejected: total gate flux x ordinary view
factor; this is exact only without in-plane drift. With a sideways drift at speed ratio
S = 0.3 the split between the two sides is 66/34 instead of 50/50.

**TPMC inflow sampling.** (chosen) exact rejection sampling of the normal velocity
component (tpmc.py only). Rejected: tabulated inverse CDF (more code, table error).

## 5. Method

### 5.1 Mesh (`mesh.py`)
gmsh Python API: build the four sides as lines (top split at x = 0.15, 0.35), physical
groups `wall`, `pump`, `gate1`, `gate2`, mesh in 1D with the panel size, read the line
elements. Return plain numpy arrays:
`p0, p1` (N,2) end points [m], `length` (N,) [m], `normal` (N,2) inward unit normal,
`tangent` (N,2) unit (p1 - p0)/length, `label` (N,) strings.
All panels oriented counter-clockwise (interior on the left), so inward normal =
(-t_y, t_x). The orientation is what makes the crossed-string formula below sign-safe.

### 5.2 View factors (`viewfactors.py`)
`F[i, j]` = view factor from panel i to panel j (derivation.md writes this F_ij; its
F_ji is j -> i). Box is convex: panels on the same straight line (decided by geometry,
not label: gate1, solid top and gate2 are collinear) get 0; all others see each other
fully. Crossed-string, with a = p0_i, b = p1_i, c = p0_j, d = p1_j (all ccw):

    F[i, j] = (|ac| + |bd| - |bc| - |ad|) / (2 L_i)

Gates are included in F (they receive particles).

### 5.3 Gate source (`gatesource.py`)  (new derivation, approved by user)
Only in-plane velocity w matters; integrating f over v_z gives
g(w) = n (beta/pi) exp(-beta |w - U|^2), U = (V_x, V_y), beta = m / (2 k T). V_z drops out.

Direction e(alpha) = cos(alpha) n_g + sin(alpha) t_g, alpha in (-pi/2, pi/2) measured
from the gate's inward normal toward its tangent. With a = U . e(alpha):

    G(alpha) = int_0^inf w^2 g(w e) dw
             = (n/pi) [ (a/2) e^{-beta U^2}
                        + (sqrt(pi beta)/2) (a^2 + 1/(2 beta)) e^{-beta (U^2 - a^2)} erfc(-sqrt(beta) a) ]

Inflow per unit gate length (U_n = U . n_g):

    gamma = int cos(alpha) G(alpha) dalpha
          = n [ e^{-beta U_n^2} / (2 sqrt(pi beta)) + (U_n / 2) erfc(-sqrt(beta) U_n) ]

For V = 0 this is n vbar / 4 and G is constant (cosine law). Both formulas verified
numerically against brute-force integration (agreement 1e-10).

Cumulative emission law of a gate (sum over its Maxwellian components k):

    H(alpha) = sum_k int_{-pi/2}^{alpha} cos(a') G_k(a') da' / sum_k gamma_k

tabulated once on a fine uniform alpha grid (cumulative trapezoid, linear
interpolation; grid size a parameter) **[builder call]**, and normalised by its own
numerical total so H(pi/2) = 1 exactly (user decision: exact conservation of the analytic
inflow Gamma). Cosine law: H = (1 + sin alpha)/2.

Adapted view factor from gate g to panel i (alpha_1, alpha_2 = directions from gate
point s to the two end points of panel i; 0 for panels on the gate's line):

    Ftilde[g, i] = (1 / L_g) int_g |H(alpha_2(s)) - H(alpha_1(s))| ds
    Y_i = sum_g Gamma_g Ftilde[g, i],     Gamma_g = L_g sum_k gamma_k

The ds integral uses Gauss-Legendre per gate panel, order a parameter **[builder call]**.
For V = 0, Ftilde must reduce to the crossed-string F exactly (up to quadrature).

### 5.4 Solver (`solver.py`)
zeta_i = 0 walls, zeta pump, 1 gates. D = diag(1 - zeta). Solve (derivation Step 6)

    (I - D F^T) N = D Y        with numpy.linalg.solve

Outputs:
- arriving rate per panel  A_i = sum_j F[j, i] N_j + Y_i   [s^-1 m^-1]
- emitted rate per panel   N_i;  per-area fluxes Phi_i = A_i / L_i, J_i = N_i / L_i
- pumped rate              sum_pump zeta_i A_i
- leaving through gate g   sum_{i in g} A_i  (includes gas that entered by the other gate)
- gate inflow Gamma_g, and fractions of the total inflow.
A `run_model(...)` function wires mesh -> view factors -> gate source -> solve and
returns a dict.

*(as built)* Gate input is completed from the panel labels (`complete_gates`): every
"gate..." panel group is an open boundary; a gate missing from the input is open with no
inflow; a gate name that is not on the panels raises ValueError. The TPMC uses the same
rule, so both models always agree on which panels are open.

### 5.5 TPMC (`tpmc.py`)  (independent check)
Shares only the panel arrays (for tallying hits). Own sampling, own ray tracing.
- Start: choose gate with probability Gamma_g / sum Gamma (Gamma from the analytic
  gamma formula), then a Maxwellian component with probability gamma_k / sum gamma, a
  position uniform along the gate, and a velocity: normal component from
  p(v_n) ∝ v_n exp(-beta (v_n - U_n)^2), v_n > 0 (exact rejection sampling;
  *(as built)* own scheme with a case split on the sign of U_n, derived in the
  docstring of `tpmc._flux_normal_component`, checked by KS tests against the exact
  CDF); in-plane
  tangential component Normal(U_t, 1/(2 beta)); v_z Normal(V_z, 1/(2 beta)).
- Diffuse re-emission (walls, non-captured pump hits): v_n = sqrt(-ln(u) / beta)
  (flux-weighted normal component), v_t, v_z ~ Normal(0, 1/(2 beta)). This is exactly
  the flux-weighted half-Maxwellian: 3D cosine law and flux-weighted speed. The
  in-plane direction is atan2(v_t, v_n); its density is cos(alpha)/2 (sin alpha
  uniform on [-1, 1]), which is the projected 3D cosine law. A comment in the code
  explains this. **[builder call: sample velocity components rather than angle +
  speed; equivalent and simpler.]** Speeds do not affect any v1 tally.
- Move in a straight line in the plane to the first box side; find the panel hit.
  Gate: leave (tally return). Pump: absorb with probability zeta, else re-emit. Wall:
  re-emit.
- Tallies per launched particle: outcome (pumped / gate1 / gate2), arrivals and
  re-emissions per panel. Scale by sum Gamma to rates. *(as built)* Error bars: the
  particles are split into n_batches batches (default 20); error = standard deviation
  of the batch means / sqrt(n_batches). This avoids storing per-particle per-panel
  counts; the resulting (det - MC)/sigma follows a Student-t distribution with
  n_batches - 1 degrees of freedom. Fixed seed; n_particles a parameter. Wall
  re-emission uses `T_wall` (default 300 K; affects no v1 tally).
- Vectorised over particles (all live particles advance one flight per numpy step)
  **[builder call; reason: a Python loop over ~1e6 flights takes minutes, the
  vectorised form seconds]**.

### 5.6 Compare (`compare.py`) and plotting scripts  *(as built, user decisions)*
- `compare.py` is a command-line tool with the same options as `show_results.py`
  (`--mesh --zeta --n --T --V --save`) plus `--particles` and `--seed`. It runs both
  models on the same panels, prints pumped and gate fractions (deterministic, MC +- sigma,
  difference in sigma) and a per-panel summary of (det - MC)/sigma, and draws the
  `show_results.py` figure with MC points and error bars added. The two reference cases
  (V = 0 and V = (+600, -600, 300) m/s) are covered by the slow test instead of a fixed
  script run.
- `show_results.py`: the deterministic model only; figure with Phi and J drawn on the
  box outline (colour = flux) and one plot per side against x or y.
- `show_mesh.py`: the panels as the model sees them (labels, nodes, inward normals).
- Use a fine deterministic mesh so panel discretisation error is small compared to MC
  sigma; strong or near-grazing drift needs a finer mesh near the corners.

## 6. Tests (pytest, written first; `tests/`)
- mesh: labels cover the right x-ranges; lengths sum to the perimeter; normals inward;
  ccw orientation.
- Analytic view factors: perpendicular plates sharing an edge,
  F = (1 + h/w - sqrt(1 + (h/w)^2)) / 2; parallel opposite plates,
  F = sqrt(1 + (h/w)^2) - h/w.
- Reciprocity L_i F[i, j] = L_j F[j, i]; closure sum_j F[i, j] = 1 (gates included);
  F = 0 for collinear panels.
- Gate source: G vs brute-force speed integral; gamma vs integral of cos G; V = 0 gives
  G constant and gamma = n vbar / 4; V_z alone changes nothing; sum_i Ftilde[g, i] = 1;
  V = 0 Ftilde equals crossed-string F; tangential drift toward +x puts more flux on the
  right wall.
- Solver: conservation sum Gamma = pumped + returned, exact to 1e-12 *(as built: H is
  normalised by its own numerical total, user decision)*; equilibrium (a) uniform J solves
  the source-free system, i.e. F^T L = L; (b) no pump, both gates V = 0 with equal n, T:
  every wall J_i = n vbar / 4 and returned = inflow.
- Refinement: pumped fraction differences shrink as the gmsh mesh size halves.
- Slow (marked `slow`): deterministic vs TPMC, fractions within 3 sigma; per panel
  *(as built)* rms of (det - MC)/sigma below 1.3 and no panel beyond 5 sigma, for V = 0
  and one drifting case. Reason: with 20 batches z is Student-t (19 dof), so "no panel
  beyond 4 sigma" over 200 panels fails ~8% of the time by chance; the rms criterion
  also catches a 0.02 error in zeta that the 4-sigma rule would pass.
- Gate input handling *(as built, final review)*: a gate with zero inflow and a gate
  missing from the input work in both models; an unknown gate name raises ValueError.
- TPMC sampling: in-plane angle of diffuse emission has sin(alpha) uniform; mean v_n
  of the gate sampler matches the analytic value; *(as built)* KS test of the full v_n
  distribution against the exact CDF; gate angles follow the deterministic H(alpha).

## 7. Files
```
reduced_model_subdivertor/
  derivation.md            the user's derivation
  show_mesh.py  show_results.py  show_moments.py  compare.py   (scripts to run)
  radiosity/               deterministic model: constants.py (k_B, u, m_D2), mesh.py,
                           viewfactors.py, gatesource.py, solver.py, moments.py
  montecarlo/              independent check: tpmc.py
  tests/test_*.py, pytest.ini (registers the slow marker; run it with -m slow)
  docs/specs/              this document and the moments design
  docs/plans/              the implementation plans
```
*(as built)* Reorganised into these folders on 2026-12-04 (no code changes); imports
read e.g. `from radiosity.solver import run_model`, `from montecarlo.tpmc import run_tpmc`.

## 8. Left to the builder
Function signatures, quadrature and table sizes (chosen to meet the tests), the
rejection-sampling algorithm, plotting style, all items marked [builder call].

## 9. Known limitations (from the final review, not fixed in v1)
- The closure tests (sum Ftilde = 1) cannot detect a wrong H(alpha): the sum telescopes
  to 1 for any monotone H. H is checked against brute force and through the slow MC
  test; a slow strong-drift MC case would strengthen this.
- Strong or near-grazing drift shows per-panel MC differences near the corners at the
  default mesh (panel-constant J); they shrink with mesh refinement.
- Outward drift above about 27 thermal speeds gives tiny negative G values from
  round-off; the inflow there is negligible.
- `compare.py` prints NaN/inf in the sigma column when the MC sigma is 0 (zeta = 0, or
  panels never hit with few particles); `run_model` with zero total inflow returns NaN
  fractions instead of an error.
