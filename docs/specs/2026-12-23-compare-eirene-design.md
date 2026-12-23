# Error of the reduced sub-divertor model against EIRENE

## Intent
Show how far the reduced model is from an isolated-sub-divertor EIRENE run, and where, with figures and
numbers that can be repeated for each new benchmark.

## Goals
1. Table: fractions of both models side by side, with the difference (reduced - EIRENE).
2. Figure `error_maps.png`: error of density, pressure, temperature and flow speed, 1 x 4.
3. Figure `error_fluxes.png`: arriving flux of both models along the boundary, error below it.
4. Table: mean, rms and largest error of each quantity.

## Non-goals
- Changes to the existing code of the reduced model.
- Error in the flow direction (add it for the drift benchmark).
- Emitted flux: a fixed fraction of the arriving flux in both models, so its relative error is the same
  apart from noise.
- The flux profile along a gate: each gate is one EIRENE surface, so only its average is compared.
- Statistical error bars.

## Error definitions
EIRENE is the reference. Positive = the reduced model is too high.

| quantity | error [%] |
|---|---|
| n, p, T | 100 (reduced - EIRENE) / EIRENE, per triangle |
| flow speed | 100 (reduced - EIRENE) / (highest EIRENE speed on the compared triangles), per triangle |
| arriving flux Phi | 100 (reduced - EIRENE) / EIRENE, per EIRENE surface |

The speed is in-plane, as in the existing maps. It is divided by the peak because a local relative error
blows up where the gas is almost still. Mean and rms are weighted by triangle area (maps) or surface
length (flux).

## Approaches
1. **Picked by the user:** solve the reduced model again on each run of the script, from the `case.toml`
   in a saved results folder. No change to the model. Costs: `gmsh` must be loaded, and later changes to the
   model code also change old comparisons.
2. Save the solution in `run.py` and load it. The result stays fixed, but the model changes and its code is
   still needed for the moments.
3. Save the moments on the model's own mesh. Needs interpolation between the meshes, which adds its own error.

## Putting both models on the same places
**Maps.** The reduced model is evaluated on the EIRENE triangles, so nothing is interpolated. EIRENE gives
triangle averages, so the model is averaged too: each triangle is cut into 4 equal ones, and n, n u and the
momentum tensor M at their centres are averaged. u, T and p are then derived from those averages. Measured on
`shielded_subdivertor` (1267 triangles):

| points per triangle | time [s] | n: rms / largest [%] | speed: rms / largest [%] |
|---|---|---|---|
| 1 | 3 | 0.085 / 0.95 | 0.36 / 3.4 |
| **4** | 14 | 0.051 / 0.42 | 0.16 / 1.7 |
| 9 | 31 | 0.044 / 0.31 | 0.11 / 0.95 |

Only triangles fully inside the sub-divertor are used. Those that stick through a gate also hold divertor
gas, so a strip along each gate stays blank.

**Fluxes.** The reduced model has more panels than EIRENE has surfaces (326 and 58 in this case). Its flux is
averaged over each EIRENE surface, weighted by length. Panels are matched by position along the segment,
as a fraction of the segment length. The segments have the same names in both models.

## Parts
**`eirene_error.py`** (needs numpy only; the reduced model is passed in, not imported):
- average of the reduced model's moments over triangles
- average of its panel flux over the EIRENE surfaces
- the errors above, and their weighted mean, rms and largest value

**`compare_eirene.py`**, laid out like `plot_subdivertor_eirene.py`. Settings in `### Case`:
the EIRENE run, the `case.toml` to solve, and the same `segments` and `strata`. It stops if the inflow through
a gate differs by more than 0.1 % between the models, so two different cases are not compared by accident.

It lives in the reduced model's folder because it needs that environment (`rmodel`), not the SOLPS one. The
EIRENE output is read with `scripts/PythonPostProcessing` of `solps-iter`, which must sit next to this folder.

## Figures
**Maps:** one colour per triangle, red-blue, symmetric around 0, cut at the 98th percentile of the absolute
error. Outline and segment names as in the existing maps.

**Fluxes:** whole boundary unrolled counter-clockwise from the start of `inner_wall`, segments separated by
vertical lines and named. Top: Phi of the reduced model on all its panels (thin line) and of EIRENE (steps).
Bottom: error per EIRENE surface (steps), with a line at 0.

Saved next to the `case.toml` that was solved.

## Checks
- Unit tests on made-up data: a linear field averages to its value at the triangle centre; a constant and a
  stepped panel flux average correctly over surfaces that don't line up with the panels; sign and weighting
  of the errors; different inflow stops the script.
- Real run `shielded_subdivertor` against the matching case (300 K, zeta 0.3, absorbance 0.5); skipped if
  the run, the reduced model or `gmsh` is absent. Limits: rms below 0.1 % for n, p and T and 0.3 % for the
  speed; flux error below 1 % on every surface.

## Builder's calls
File and function names, 4 points per triangle, the 0.1 % inflow limit, test limits.
