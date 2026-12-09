# Gate absorbance: design

## Intent

Today a gate absorbs everything that reaches it from inside (wish-list item 9). That may
make the comparison with SOLPS harder: in SOLPS, gas leaving the sub-divertor can come
back. Add an absorbance α per gate:
- α = 1: perfect absorption, as now;
- α = 0: diffuse reflection;
- in between: a fraction α leaves and the rest is re-emitted diffusely at a gate
  temperature T_gate.

This change stands on its own. The gate-profile design
(`2026-12-09-gate-profiles-design.md`) is parked until we have settled what the comparison
with SOLPS is for.

## Decisions (with the user)

- One α per gate, in [0, 1], default 1. Existing cases do not change.
- Re-emission is diffuse (cosine law) at T_gate, with T_gate taken from the gate's own
  Maxwellians, weighted by their inflow (see below).

## Approaches

- **Gate as a partly capturing panel (chosen).** The model already treats every panel the
  same way: it captures a fraction ζ of what arrives and re-emits the rest diffusely at
  its temperature. Gates are panels with ζ = 1. Setting ζ = α on gate panels and giving
  them a temperature is the whole change, in both models.
- A separate "returning flux" source added to the gate inflow. It is the same physics,
  written as an iteration outside the solve. It adds code and no capability.

## Goals

1. `run_model` and `run_tpmc` take an absorbance and a reflection temperature per gate.
2. The case file has them per gate section.
3. The moments include the gas re-emitted by gates.
4. Results and the header text show them.

## Non-goals

- A non-diffuse (specular, or plasma-shaped) return law.
- Deriving α from SOLPS. That is a question for the comparison, not for this change.
- Gate profiles (parked spec).

## Anti-goals

- No change in results for α = 1.
- No silent double counting. The docs must say that α < 1 assumes the inflow fed in is
  fresh gas only. SOLPS's total inward flux already contains gas that left and came back,
  so it pairs with α = 1.

## Design

### Physics

- Gate panel capture probability ζ_gate = α_g. The radiosity solve
  (I - D Fᵀ) N = D Y, D = diag(1 - ζ), does not change.
- Leaving rate of gate g = α_g × (arrivals on g). This is the "leaving" result, and
  inflow = leaving + pumped still holds.
- Re-emitted gas: diffuse at T_gate, over the gate's panels, like a wall.
- T_gate = Σ_k γ_k T_k / Σ_k γ_k over the gate's components, where γ_k is the
  `inflow_per_length` of component k. It may be overridden per gate by `T_reflect`.
  A gate with α < 1 and no inflow must give `T_reflect` (error otherwise). With α = 1,
  T_gate is not needed and not checked.
- No sink at all (every α = 0 and ζ_pump = 0): there is no steady state. `run_model` and
  `run_tpmc` raise ValueError ("no sink: ...") instead of solving a singular system.

### Code

- `radiosity/solver.py`:
  - `panel_zeta(panels, zeta_pump, absorbance)`: gates take α (default 1).
  - `run_model(..., absorbance=None, T_reflect=None)`: both are dicts
    gate label → value, missing gates default to α = 1 and to the flux-weighted T.
  - The result gains "absorbance" and "T_gate" (complete dicts per gate). Gate panels
    get T_gate in "T_panel" (NaN when α = 1, as now).
- `radiosity/gatesource.py`: `gate_temperatures(panels, gates, absorbance, T_reflect)`
  returns dict label → T_gate (NaN where α = 1), with the errors above. Used by both
  models.
- `radiosity/moments.py`, `wall_moments`: gate panels are no longer skipped. Their
  re-emitted J = N/L at T_panel is added like a wall's. A gate with α = 1 has N = 0 and
  adds nothing (skip NaN-T panels with J = 0 so that no NaN enters).
- `montecarlo/tpmc.py`: `run_tpmc(..., absorbance=None, T_reflect=None)`. At a gate a
  particle leaves with probability α_g and is counted in "leaving"; otherwise it is
  re-emitted diffusely at T_gate, by the same code as the walls.
- `compare.py`: passes both through to the two models.
- `run.py`: optional keys in each gate section, `absorbance` (float in [0, 1]) and
  `T_reflect` (float > 0). `describe` prints `absorbance α, re-emitted at T_gate K` for
  gates with α < 1. A saved run keeps both, as it keeps the gates.
- `derivation.md`: ζ on gates = α, re-emission at T_gate, the T_gate rule, and the
  double-counting note.

### Tests

- α = 1 (and absent keys): Y, N, the fluxes and the moments are the same as before. The
  existing suites stay green.
- α = 0 at every gate, ζ_pump > 0: pumped fraction = 1 and leaving = 0, to solver
  precision.
- Conservation at α = 0.5: inflow = leaving + pumped.
- Equilibrium: the box, ζ_pump = 0, all gates α = 0.5, gate Maxwellians at rest at the wall
  T with n_in. The gas inside is a uniform Maxwellian with n = n_in / α, at rest. This
  holds because each gate then emits n_in v̄/4 + (1 - α) n v̄/4 = n v̄/4, like a wall.
- T_gate: two components give their flux-weighted T; `T_reflect` overrides it; α < 1
  without inflow and without `T_reflect` raises.
- No sink raises ValueError.
- Deterministic vs Monte Carlo at α = 0.5 on the box and on JT-60SA (slow): pumped and
  leaving fractions within their MC errors; cell moments within the shift/scatter check.
- Case file: the new keys parse; out-of-range values give errors in the usual style.

## Left to the builder

- The exact wording of errors and the header line.
- Whether `panel_temperatures` takes T_gate or run_model fills the gate panels after it.
