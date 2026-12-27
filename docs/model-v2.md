# Model version 2 (27 December 2026)
Tag **`model-v2`**, and **`model-v2.1`** with the same answers, run10 in 99 instead of 166 s, and this page corrected after review. Version 1 (`docs/model-v1.md`: what the model is, how good it is) plus the measured inflow in the standard model. Scope: D2 only, the plasma does not respond.
Without measured inflow the answers are those of version 1; `tests/test_version1.py` checks that.

## Go back to it
```
git worktree add .worktrees/v2 model-v2.1       # beside the current work, nothing is overwritten
cd .worktrees/v2
source setup.csh                              # modules (2024a toolchain, Python 3.12)
python3 -m pytest -q tests/test_version1.py tests/test_version2.py   # the stored answers, under a minute
```

## New
- **Measured inflow for the standard model:** `model.solve(..., arriving={gate: {"place", "velocity", "strength"}})`. Every molecule keeps its place, direction and speed. Which temperature group it belongs to: the most likely sum of Maxwellians, no fitted number.
- **`S`** (number of speeds) now also works for the standard model (for the cold group; `S_hot` for the others); it was ignored.
- **`run_collisions.py`** uses the standard model. `--collisions eirene` gives EIRENE's collisions, as before. The option `--prandtl` is gone.
- A mesh size given as a function of place works with the choice of groups.

## How good the new part is (details: docs/research/2026-12-27-real-inflow.md)
Difference with our own particle simulation of the same gas, in %:
| Inflow | pumped | gate 1 | gate 2 | density |
|---|---|---|---|---|
| run10, all 99 000 molecules, walls 812 K, density of run10 | -1.2 | +0.1 | +0.1 | -1.4 |
| the same, 3 times denser | -1.1 | 0.0 | +0.1 | -2.0 |
| slanted hot beams next to cold gas, Kn 3 / 1 / 0.3 | +0.3 / +0.5 / +1.1 | 0.0 / -0.2 / -0.9 | -0.2 / -0.2 / -0.1 | +0.1 / +0.3 / +0.1 |

These use one cross section of D2 in solver and simulation. The model as delivered (measured viscosity) is 1.4 % low in the first row, and 0.5 to 2.8 % low over the other cross sections tried. BGK as in EIRENE: 4.5 to 7 % high. No collisions at all: 2.3 % low.

With the old even inflow the pumped gas of the first row is 4 % too low, without temperature groups 4 % too high.

**Closed loop with EIRENE** (run10, D2-D2 collisions, frozen plasma, 3 rounds): stable; pumped 4 to 7 % less than with EIRENE's collisions, as expected from the above. The gates were not fully settled (1 %).

**Speed:** run10 with its plate takes 99 s on one core, about 40 s of it to choose the groups; 5 s with EIRENE's collisions. The groups cost the time.

## Limits (besides those of version 1; its points on the measured inflow and `run_collisions.py` are solved)
- **Fast, narrow beams in dense gas:** pumped gas up to 6 % too low at Kn 0.1 (beam of 9000 m/s with 20 % of the flux), 2 % at Kn 0.3; narrower groups do not help. The inflow of run10 is not like that.
- Energy that goes back up gate 2 in run10: 2 % too low, 4 % at three times the density, with this cross section; with another it can differ by several per cent.
- The gaps beside the pump plate of run10 were left out of the particle simulation.
- The inflow is an input: in a run with SOLPS it has to be measured again when the plasma changes.
