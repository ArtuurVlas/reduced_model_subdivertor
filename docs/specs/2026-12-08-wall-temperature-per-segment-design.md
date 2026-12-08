# Wall temperature per segment — design

Status: proposed 2026-12-08 (user's note 3); implemented 2026-12-08
(docs/plans/2026-12-08-wall-temperature-per-segment.md).

## Why

The walls and the pump of the sub-divertor are not all at the same temperature
(e.g. a cold pump, a hot wall near the plasma). Today one `T_wall` sets every wall
and the pump. The user wants one constant temperature per boundary segment, set in
the input file. Not per panel: that would depend on the mesh.

## Goals

- Each wall segment and the pump gets its own constant temperature from the input.
- `T_wall = 300.0` (one number) keeps meaning "all walls and the pump".
- The deterministic model and the Monte Carlo use the same temperature per panel.

## Non-goals

- Temperature profiles along a segment (later; the format below leaves room for it).
- Arbitrary geometry (note 2). The design must not block it.
- A per-segment option on the command line of the standalone scripts: `--T_wall` stays one number.

## Anti-goals (a failure even if it runs)

- A segment silently left at a default temperature because its name was misspelled or missing.
- Wall names such as "left" or "top" inside the solver, moments or Monte Carlo code
  (that breaks with arbitrary geometry).
- Any change in the fluxes: J, Y and the pumped and gate fractions do not depend on
  wall temperature, and must stay bit-identical.

## Approaches considered

1. Constant per segment (chosen by the user: keep it simple for now).
2. Constant or profile per segment, placed by x or y (deferred: profiles later).
3. Profile by fraction along the segment (deferred, may come back with arbitrary geometry).

For naming the walls: rename the labels ("wall_left", ...) vs. a separate
`segment` field next to the label. Chosen: a separate field, because everything
that checks `label == "wall"` keeps working.

## Design

**Segments on the panels.** The panel dict gets a field `segment` (N,) of names.
The box builder names its boundary lines `pump` (bottom), `right`, `top` (the wall
piece between the gates) and `left`, and `gate1`, `gate2`. The names are carried
through gmsh as the physical groups; `label` is derived from them as now
("pump", "gate1", "gate2", every other name "wall"). Only the box builder knows the
names; with arbitrary geometry they will come from the geometry input.

**Input.** In `case.toml`, `T_wall` is either one number or a table:

```toml
[model]
mesh_size = 0.01
zeta = 0.21

[model.T_wall]        # [K], one per segment
left = 300.0
right = 450.0
top = 300.0
pump = 77.0
```

The table must name exactly the non-gate segments: a missing or unknown name is an
error that lists the valid names; each value finite and > 0; a gate name is an
error (gates have their own Maxwellians).

**One mapping, used by both models.** A single function turns `T_wall` (number or
dict) and the panels into one temperature per panel (N,) [K], NaN on gate panels,
with the checks above. `run_model` stores the result's per-panel temperatures and
the per-segment dict; the moments read the per-panel temperatures. `run_tpmc`
takes `T_wall` from the input as now (never from the deterministic result) and uses
the same function, so a re-emitted particle gets the temperature of the panel it hit.

**Moments.** The wall closed form is already per panel; beta becomes an array
over the panels (derivation.md "Moments in 2D" item 3 with T_i per panel).

**Output.** The printed case line lists the segment temperatures when they differ.
The temperature map stays centred on one value: the length-weighted mean of the
wall and pump temperatures (equal to `T_wall` when uniform).

## Constraints

- Uniform `T_wall` gives the same moments as before (to rounding), and identical fluxes.
- Fail loudly on bad input, with the key named (as the rest of run.py does).

## Left to the builder

- Function and field names beyond `segment`; where the mapping function lives.
- How load_case checks the table (it knows the box segment names, like it knows the gates).
- Tests: uniform number vs. a table with all segments equal; flux invariance;
  a mixed-temperature case checked against the Monte Carlo (slow test).

## Calls I made (check these)

- A wall split in several pieces by the gates gets one name (all "top" pieces share it).
- The temperature map is centred on the length-weighted mean wall temperature.
- `--T_wall` on the command line stays a single number.
