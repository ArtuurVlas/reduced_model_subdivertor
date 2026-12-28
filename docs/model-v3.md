# Model version 3 (28 December 2026)
Tag **`model-v3.1`**: same solver and same runs as `model-v3`, this page corrected after an independent review. The solver of version 2.1, unchanged (`docs/model-v2.md`), plus a closed loop with SOLPS in which **the plasma responds**. Scope: D2 only below the gates.

## Go back to it
```
git worktree add .worktrees/v3 model-v3.1         # beside the current work, nothing is overwritten
cd .worktrees/v3
source setup.csh                              # modules (2024a toolchain, Python 3.12)
python3 -m pytest -q tests/test_version1.py tests/test_version2.py   # the stored answers of the solver
```
The stored answers cover the solver. On this state all 551 normal tests pass (1 skipped); the 11 slow ones were not run again, the solver has not changed since version 2.1. The loop with SOLPS has no automatic test: it needs SOLPS-ITER, the case run10 and hours of computing.

## New
- **`docs/research/reference_checks/plasma_loop.sh`**: SOLPS runs a block of time steps with the gas that comes back through the gates held fixed; EIRENE's molecules at the gates are then the inflow of our solver; its answer is the new returned gas. Block after block.
- **`RESPOND` in `coupling_test_inputs.py`**: numerics with which the particle balance of the plasma closes.
- **`responding_compare.py`**, **`balance_check.py`**: comparison with EIRENE alone, and the balance.

## How good it is (details: docs/research/2026-12-27-responding-plasma.md, sections 5 and 7)
Case run10, D2-D2 collisions only, straight slice, no plate 74. Reference = EIRENE alone, 3300 steps; the loops ran 18 blocks of 100 steps. Averages: gas over the last 90 snapshots (about 1200 steps) of the reference and the last 6 blocks of the loops; plasma over the last 1200 and 600 steps.

| | EIRENE alone | loop, EIRENE's collisions | loop, standard model |
|---|---|---|---|
| share pumped (%) | 5.29 +- 0.05 | 5.39 +- 0.02 | 4.84 +- 0.02 |
| up through gate 1 (1e22 D2/s) | 7.96 | 7.92 | 8.49 |
| up through gate 2 (1e22 D2/s) | 7.10 | 7.02 | 8.17 |
| plasma density in the two divertor regions | 1 | 1.010, 1.008 | 1.037, 1.028 |
| Te there | 1 | 0.999, 1.001 | 0.980, 0.990 |
| entering the sub-divertor (1e23 D2/s), follows from the share | 1.59 | 1.58 | 1.75 |

- **The coupling works:** with the same collisions the loop agrees with EIRENE alone within 1 % for the gas going up and the plasma, and within 2 % for the share pumped, which is probably 1 to 2 % high.
- **The standard model** pumps a 9 % smaller share. Puff and core fix what must be pumped, so 10 % more gas enters below the gates, 7 and 15 % more goes back up through gate 1 and 2, and the divertor plasma becomes about 3 to 4 % denser.
- **Cause: the collision model.** With the same inflow, changing only the collisions lowers the share by 9.4 to 10.0 %. It is not the viscosity of real D2 (BGK with that viscosity pumps 1.3 % more, one block), but the form of EIRENE's BGK with one temperature.
- **No tests:** the pumped flux and the flux that enters. The loop scales the returned gas until pumped = puff + core, so entering = needed / share.

## Limits (besides those of version 2)
- One case, one pump setting. The loops are not steady yet: over the last 6 blocks the divertor density still falls, by 2.5 % (EIRENE's collisions) and 1.3 % (standard model). The profiles at the targets were not compared.
- D atoms below the gates are still followed by EIRENE.
- The case has the constant fast reflection of 0.1 at the walls (RINTEG), as all production runs until now. It is the same in all three columns, but the plasma is not the one with the right reflection, and it is not shown that the 9 % and the 3 to 4 % hold with TRIM.
- Atoms that cross the core boundary vanish in these runs (`eirene_ionizing_core` 0): 11 to 13 of 2864 A, no effect on the comparison.
- The complete run10 (all collisions, plate 74, full torus) does not close its particle balance yet; the case above does.
- Reviewed after `model-v3` was tagged (solver unchanged, flux numbers and way back repeated); corrections in `model-v3.1`.
