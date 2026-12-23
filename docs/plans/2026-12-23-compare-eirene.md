# Error of the reduced sub-divertor model: implementation plan

**Goal:** error maps, flux error along the boundary and error tables, reduced model against EIRENE.
**Spec:** `docs/specs/2026-12-23-compare-eirene-design.md`
**Architecture:** pure functions in `eirene_error.py` (the reduced model is passed in), one script that
loads and solves the reduced model.
**Tech stack:** numpy, matplotlib, pytest, plus gmsh for the script (modules of the reduced model's setup.csh).
**Execution:** natively in one session, as the user asked for plan and build together. No commits without asking.

## Global constraints
- Error = 100 (reduced - EIRENE) / EIRENE; speed divided by the highest EIRENE speed on the compared triangles.
- Averages: n, n u and M over 4 points per triangle, then u, T, p. Fluxes weighted by length.
- No changes to the existing code of the reduced model.

## Review focus (each pinned by a test)
1. Two different cases compared: error naming the gate and both inflows.
2. A segment that the reduced model doesn't have: error naming the segment.
3. Panels that don't line up with the EIRENE surfaces: length-weighted average.
4. Flow in the reduced model: T must not include the flow energy.
5. Triangles that stick through a gate: not compared.

## Tasks
- [ ] **1. `Calc/subdivertor_gas.py` (in PythonPostProcessing)**: split off `subdivertor_triangles(tria, outline) -> (touching, inside)`,
      boolean per triangle. `subdivertor_gas` uses it, with unchanged results. Test: a triangle through the gate.
- [ ] **2. `eirene_error.py`**:
      `average_over_triangles(moments, corners, mass) -> dict(n, T, p, speed)`,
      `average_over_panels(reduced, panels) -> Phi per EIRENE surface`,
      `error_percent(reduced, eirene, scale=None)`, `error_summary(error, weight) -> (mean, rms, largest)`,
      `check_same_inflow(eirene, reduced, tolerance=1e-3)`. Tests: review focus 1-4, sign, weighting.
- [ ] **3. `compare_eirene.py`** and exports. Test on the real run with the limits of the spec.
