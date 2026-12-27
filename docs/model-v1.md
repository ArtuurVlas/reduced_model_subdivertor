# Model version 1 (27 December 2026)
**Followed by version 2 (`docs/model-v2.md`).** This page describes the state at the tags below.

Tag **`model-v1`**, and **`model-v1.1`** with the same solver, this page corrected after review and a sharper test. The first version of the sub-divertor model with collisions that is good enough to build on. A fixed point to go back to, not the final model.

## Go back to it
```
git worktree add .worktrees/v1 model-v1.1     # beside the current work, nothing is overwritten
cd .worktrees/v1
source setup.csh                            # modules (2024a toolchain, Python 3.12)
python3 -m pytest -q tests/test_version1.py # the stored answers of this version, about 25 s
```
**To see whether a later change moved the answers:** run `tests/test_version1.py` in the new work. It compares pumped gas, flow up the gates, mean density and temperature of 12 cases with the values stored here (0.002 %; on another machine or with another gmsh perhaps a little more). To find the commit that did it: `git bisect start HEAD model-v1.1`, then `git bisect run python3 -m pytest -q tests/test_version1.py`.
All 47 benchmark cases (74 minutes of one core, divided over 6 here): `python3 docs/research/reference_checks/benchmarks.py --jobs 6`; it lists what differs from the stored results.

## What it is
`collisions.model.solve(geometry, mesh_size, gates)`: density, velocity, temperature and flows of D2 below the gates, 2D slice, any polygon shape, from free molecular to continuum.

| `collisions=` | Meaning |
|---|---|
| `"real"` (standard) | ES-BGK with the measured viscosity of D2, hot molecules in temperature groups of their own |
| `"eirene"` | BGK with the collision rate of EIRENE: use this to compare with EIRENE |
| `"none"` | free molecular, the view factor model |

D atoms: `collisions.atoms.solve`. Measured inflow from EIRENE: `arriving=`, for `"eirene"` and `"none"` only.

## How good it is
| Checked against | Result |
|---|---|
| Constructed exact solutions, Kn 10 to 0.01 (temperature groups: to 0.1) | converges, second order (1.65 at Kn 0.01) |
| Navier-Stokes, lid-driven cavity, Re 100 | converges to it, 0.015 % left on 96 x 96 cells with slip taken out |
| 34 published cases (Boltzmann, DSMC, measurement) | heat between hot and cold walls: ES-BGK -4 to +2 %, groups -3 to +3 % |
| Hot gas beam into cold gas, 6 cases, our own particle simulation | rms density error at Kn 1: ES-BGK 3.2 %, groups 0.4 % |
| Our own particle simulation of D2, 11 cases (9 in the JT-60SA shape, 2 in another) | pumped gas 1.1 % off on average, 2.1 % at most |
| EIRENE, coupled loop, plasma of run10, frozen; **with `"eirene"` and the measured inflow, not the standard model** | gates within 1 %, pumped +1.0 to +1.4 % (EIRENE's own spread about 1 %) |

## What it can not do, or was not tested
- No run with SOLPS in which the plasma responds.
- Measured inflow does not work with the standard model.
- `run_collisions.py` (the command line program) still uses BGK with EIRENE's rate, not the standard model.
- With D atoms the D2 has no temperature groups: even a trace of D changes the pumped gas by 1.6 % in a case with 5 % hot gas; run10 with atoms pumps about 4 % more than EIRENE, uncertain by 5 %.
- No rotational heat of D2, no helium or neon, no 3D effects. EIRENE was compared only in the JT-60SA shape.
- No solution (an error, not a wrong answer) for strong shocks, dense hot gas next to a pump that takes everything, and Kn below about 0.0001.

Reports: `docs/research/`, work list `docs/research/NEXT.md`. The EIRENE runs behind the comparisons are only on scratch (`coupling_test/`, 23 GB, not backed up); the numbers are in the reports.
