# Gate inflow profiles from SOLPS: design

## Intent

Compare the sub-divertor model with SOLPS-ITER (EIRENE) for JT-60SA by feeding both the
same D2 inflow through the gates. Today a gate takes Maxwellians {n, T, V}, uniform along
the gate. SOLPS gives a gas state that varies along the gate line. The model should take
the **inward flux along each gate** as input, in piecewise-constant bins, and a converter
should estimate that from a SOLPS run.

## Decisions (made with the user)

- Input quantity: the inward D2 particle flux through the gate, with T and V setting its
  angle and energy spread.
- Source for now: estimated from EIRENE's fort.46 (cell n, T, V), as the inward half of the
  drifting Maxwellian with those moments. A later EIRENE surface tally on the gate line can
  replace the estimate without changing the input format. Keeping V matters: in a two-way
  gas, the fit with V gives the inward flux to 2-7 %; dropping V gives it 20-40 % low.
- Molecules only. D atoms crossing the gate are not fed in; the converter reports their
  estimated inward flux so the dropped part is visible.
- Piecewise-constant bins (approach A).

## Approaches considered

- **A. Piecewise-constant bins (chosen).** Each gate is cut into intervals with their own
  flux, T, V. This matches fort.46, which is constant per triangle, so one bin per crossed
  triangle (or B2 cell). A uniform gate is one bin, so existing inputs keep working.
- B. Smooth, linearly interpolated profile. Needs an angle law per Gauss point and
  inverse-CDF sampling in the Monte Carlo, and invents smoothness the data do not have.
- C. Gate-averaged flux only. Smallest, but drops the profile.

## Goals

1. A gate component may cover only a stretch of its gate, and may give its strength as an
   inward flux instead of n.
2. Both models (radiosity with its moments, and the TPMC) use those stretches.
3. A case file can point a gate at a profile table (CSV).
4. A converter script writes those tables from a SOLPS run and a geometry file.
5. A JT-60SA case that uses them.

## Non-goals

- D atoms (molecules only, for now).
- Changing how gates absorb (wish-list item 9: everything reaching a gate still leaves).
  Kept in mind: with SOLPS inflow fed in, the outflow through the gates is a result to
  compare, not an input.
- An EIRENE surface tally on the gate line (needs a SOLPS rerun).
- Smooth profiles; T_wall profiles; ζ matching.

## Anti-goals

- Existing case files must give the same results as before (to rounding; the box
  regression tests keep their tolerances).
- No path that silently drops the drift V.

## Design

### 1. Gate component

A component stays a dict {n, T, V}, with one new optional key:

- `s = (s0, s1)` [m]: the stretch of the gate it covers, measured along the gate from its
  first point (the gate segment's point in the geometry file) toward the next segment.
  Default: the whole gate, (0, L).

Input may give `flux` [m^-2 s^-1] (inward particles per second per m² of gate) instead of
`n`, never both. It is turned into n at input: `n = flux / inflow_per_length({n: 1, T, V}, normal)`.
Internally every component has n, so the physics code sees one form.

Checks: 0 <= s0 < s1 <= L, where ends outside [0, L] by at most 1e-6 m are clipped (mm vs cm
rounding); flux >= 0; flux > 0 with an inward flux per unit density that is 0 (extreme
outward drift) is an error. Components of one gate may overlap (two populations add) and
may leave gaps (no inflow there).

### 2. Case file

```toml
[gate1]
profile = "gates/jt60sa_gate1.csv"        # relative to the case file
maxwellians = [ { flux = 1e21, T = 812, V = [0, 0, 0], s = [0.0, 0.05] } ]
```

`maxwellians` items accept `n` or `flux` and an optional `s`. `profile` reads a CSV whose
rows become components. A gate may have either or both; all components add. The results
folder keeps a copy of each profile file, as it does for the geometry file.

CSV: `#` lines are comments, then a header line and one row per bin:
`s0_m, s1_m, flux_m2s, T_K, Vx_ms, Vy_ms, Vz_ms` (x = R, y = Z, z = toroidal).

### 3. Deterministic gate source (`radiosity/gatesource.py`)

Per component c, not per gate:
- inflow Γ_c = (s1 - s0) γ_c [s^-1 m^-1];
- its own angle law H_c(α) from `emission_cdf([c], ...)`;
- its own factors Ftilde_c, with Gauss-Legendre points over [s0, s1] only.

Then Y = Σ_c Γ_c Ftilde_c, and the gate's inflow is Σ_c Γ_c over its components. A
whole-gate component uses the same Gauss points as today, so old cases are unchanged.

### 4. Moments (`radiosity/moments.py`, `gate_moments`)

Each visible run of a gate is clipped to the component's [s0, s1] before the Gauss sum
over directions. A run that misses the stretch adds nothing.

### 5. Monte Carlo (`montecarlo/tpmc.py`)

A start component is chosen in proportion to Γ_c over all gates; the position is uniform
in its [s0, s1]; the velocity comes from `sample_gate_inflow` with its T and V, as now.
The per-gate inflow and leaving tallies are unchanged.

### 6. Converter (`solps_gate_profile.py`, top level)

`solps_gate_profile.py RUN_DIR GEOMETRY OUT_DIR` writes one CSV per gate.

- Triangle mesh: fort.33 nodes (cm → m), fort.34 corners, fort.35 column 11 (IXTRI).
  Data cell of a triangle: IXTRI if > 0 (a B2 cell); otherwise void triangles are numbered
  max(IXTRI) + 1, + 2, ... in triangle order (as b2plot `ntread.F` / `extend.F`). The total
  must equal the cell count in the fort.46 header. Checked on the JT-60SA run:
  3456 + 13393 = 16849.
- fort.46 D2 fields: `pdenm` [cm^-3] (×1e6 → m^-3); `edenm` [eV cm^-3] (×1e6 → eV m^-3);
  `vxdenm, vydenm, vzdenm`: momentum densities [g cm^-2 s^-1], so U = vxdenm / (n m_D2)
  with b2plot's conversion: `vx = vxdenm / pdenm / (m_amu · m_p · 1000) / 100` [m/s].
- T: k T = (2/3) (edenm / n - ½ m |U|²), taking edenm as the total kinetic energy density
  (b2plot labels it "energy density (eV m^-3)"). Checked on the JT-60SA run: the triangles
  along gate1 give n 1.2-2.1e18 m^-3, T 1000-6400 K, |U| 0.5-1.5 km/s (5-95 %), which is
  plausible.
- On the JT-60SA run gate1 crosses 22 void triangles; gate2 crosses 73 triangles, 58 of
  them B2 plasma cells, some with n = 0 (skipped, so gaps in the table).
- For each gate (straight, from the geometry; mm → m): clip the gate line to every
  triangle, giving intervals [s_in, s_out]. Map them to cells and merge neighbouring
  intervals of the same cell. Skip cells with n = 0. flux = γ(n, T, V) with the gate's
  inward normal (the same function the model uses). Error if the gate leaves the mesh.
- Printed summary per gate: total D2 inflow [s^-1 m^-1], flux-weighted mean T, T range,
  number of bins, and the D atom inward flux estimated the same way (not written, not used).
- CSV header comments: run dir, fort.46 modification time, geometry file, gate name.

### 7. Output

- `describe`: for a gate with a profile, one line with the file, the number of bins, the
  total inflow and the T range, instead of listing every bin.
- The gate's segment plot gets the inflow flux as a step line. (My call; small.)

### 8. Case

`case_jt60sa_solps.toml`: as `case_jt60sa.toml`, with both gates on converter tables from
`solps-iter/runs/JT60SA_narrow_Donly/run`.

## Tests

- Old input: a whole-gate {n, T, V} component gives the same Y, inflow and moments as
  before (existing tests stay green).
- Splitting a uniform gate into two bins with the same values gives the same Y and
  moments as one bin (to quadrature accuracy).
- `flux` input: inflow = flux · (s1 - s0) exactly; n round-trips.
- A half-gate bin conserves particles: inflow = leaving + pumped.
- Deterministic vs Monte Carlo with a profile (slow test): pumped fraction and cell
  moments agree (shift/scatter as now).
- Case file: `profile` parsing, bad rows, s outside the gate, n and flux both given.
- Converter on a small synthetic mesh written by the test (two B2 cells + void triangles,
  a known fort.46): mapping, units, merged intervals, flux values.
- Converter on the real JT-60SA run (slow, skipped if the folder is missing): coverage is
  the whole gate, T in a plausible range (100-10000 K), inflow > 0.

## Left to the builder

- Gauss points per bin (scale with bin length; enough to keep the closure tests).
- CSV reading details and error wording, in the style of `run.py`.
- Plot details.
