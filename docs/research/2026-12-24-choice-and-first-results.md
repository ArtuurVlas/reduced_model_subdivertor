# Choice of method and first results (2026-12-24)

## Choice
Built: **long characteristics (tracks) with GMRES**, collisions/moc.py + tracks.c. BGK, unknowns n, u, T per triangle and the
re-emission per panel; the full Maxwellian and the density-dependent collision rate are handled in an outer loop.
Why, from the round 1 reports and the critic:
- UGKS: its advantage is cells larger than the mean free path; not needed down to about Kn 0.1 (ugks-finite-volume.md).
- Monte Carlo: no gain from Kn 0.1 up, and noise (monte-carlo-bgk-validity.md). Kept as an independent check.
- Two simple models: the gap between them is about Kn 10 to 0.1 (two-simple-models.md). Free-molecular stays the baseline.
- Integral equation with a dense or hierarchical matrix: exact without collisions, but everything is rebuilt when the density,
  and so the collision rate, changes. Second choice, and a possible check at high Kn.
- GSIS: speeds up a kinetic solver at the dense end. Later, only if the GMRES iterations become the bottleneck.
No publication was found that combines characteristics and GMRES for BGK gas (critic.md): the checks below carry the weight.

## Checks
| Check | Result |
|---|---|
| No collisions, against the view factor model | pumped 0.3604 (0.3605); gate split off by up to 0.0005 (48 line directions) |
| Gas in equilibrium | uniform to 1e-8 (Kn 10 and 1) |
| Particle balance | 1e-6 to 1e-4, set by the GMRES tolerance |
| Lid-driven cavity, linearised (reference_checks/cavity.py) | lid shear within about 1 %, vortex flow within 1 % of the published range, delta 1-10 |
| Independent Monte Carlo in the solver's own background, Kn 2.5 | change of the pumped fraction 0.0176 +- 0.0003, solver 0.0177 |

## Against EIRENE (change by collisions, x 1e-5; full Maxwellian, 7 mm mesh)
| Kn | pumped, solver / EIRENE | gate 1 | gate 2 |
|---|---|---|---|
| 30 | 128 / 119 | -46 / -45 | -82 / -74 |
| 10 | 425 / 391 | -199 / -180 | -226 / -211 |
| 5 | 891 / 827 | -465 / -425 | -427 / -403 |
| 2.5 | 1771 / 1644 | -977 / -910 | -795 / -734 |

Maps at Kn 10 and 2.5: density within 0.3-0.5 % rms, temperature 0.5 K, velocity about 2 m/s (rms velocity 112-116 m/s).
Time 6-11 s on 2 cores, against about 25 core-hours for EIRENE (which solves a more general problem and was not tuned for speed).

Kn 1 (4 mm mesh): pumped +3865 against +3522 in EIRENE (0.3986 / 0.3956), 10 % larger.

## Why the solver's effect is larger than EIRENE's
At Kn 10 and 2.5, change of the pumped fraction x 1e-5 (scripts in reference_checks/):

| | Kn 10 | Kn 2.5 |
|---|---|---|
| Solver, own 10 mm cells | 422 | 1764 |
| Solver, rate, drift and temperature averaged over EIRENE's 15 mm triangles (cells_eirene.py) | 408 | 1701 |
| EIRENE | 391 +- 6 | 1644 +- 7 |

- **About half is EIRENE's grid**: it holds the rate, drift and temperature constant per triangle, but keeps the exact collision
  positions. The solver on a conforming 15 mm mesh does not show this (421 at Kn 10), because its density is flat per cell too.
  The mapping to EIRENE's triangles goes by cell centre, so this number is approximate.
- **The other half (about 4 %) is not explained.**
- Ruled out: the rate EIRENE uses (RESN / RESDEN in run.log agrees with the formula within about 1 %, usedrate.py), the velocity
  after a collision (full Maxwellian with drift), the gate sources (300 K, no drift), noise in the averages.
- A finer triangle grid in one EIRENE run (e.g. Kn 2.5) would test the grid explanation directly.
