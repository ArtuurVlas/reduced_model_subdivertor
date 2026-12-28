# Model version 3 (28 December 2026)
Tag **`model-v3`**. The solver of version 2.1, unchanged (`docs/model-v2.md`), plus a closed loop with SOLPS in which **the plasma responds**. Scope: D2 only below the gates.

## Go back to it
```
git worktree add .worktrees/v3 model-v3         # beside the current work, nothing is overwritten
cd .worktrees/v3
source setup.csh                              # modules (2024a toolchain, Python 3.12)
python3 -m pytest -q tests/test_version1.py tests/test_version2.py   # the stored answers of the solver
```
The stored answers cover the solver. On this state all 551 normal tests pass (1 skipped); the 11 slow ones were not run again, the solver has not changed since version 2.1. The loop with SOLPS has no automatic test: it needs SOLPS-ITER, the case run10 and hours of computing.

## New
- **`docs/research/reference_checks/plasma_loop.sh`**: SOLPS runs a block of time steps with the gas that comes back through the gates held fixed; EIRENE's molecules at the gates are then the inflow of our solver; its answer is the new returned gas. Block after block.
- **`RESPOND` in `coupling_test_inputs.py`**: numerics with which the particle balance of the plasma closes.
- **`responding_compare.py`**, **`balance_check.py`**: comparison with EIRENE alone, and the balance.

## How good it is (details: docs/research/2026-12-27-responding-plasma.md, section 5)
Case run10, D2-D2 collisions only, straight slice, no plate 74. 18 blocks of 100 steps; reference = EIRENE alone, 3300 steps.

| | EIRENE alone | loop, EIRENE's collisions | loop, standard model |
|---|---|---|---|
| entering the sub-divertor (1e23 D2/s) | 1.59 +- 0.01 | 1.58 +- 0.02 | 1.75 +- 0.01 |
| share pumped (%) | 5.29 +- 0.05 | 5.39 +- 0.01 | 4.84 +- 0.01 |
| mean plasma density in the two divertor regions | 1 | 1.003, 0.995 | 1.024, 1.022 |
| Te there | 1 | 1.006, 1.009 | 0.986, 0.993 |

- **The loop reproduces EIRENE** when both use the same collisions (middle column): this is the test of the coupling.
- **The standard model** pumps a 9 % smaller share. Puff and core fix what must be pumped, so 10 % more gas enters below the gates; the divertor plasma becomes 2 % denser.
- The pumped flux itself is no test: the loop scales the returned gas until pumped = puff + core.

## Limits (besides those of version 2)
- One case, one pump setting. Close to steady, not proven steady; plasma numbers come from single end states.
- D atoms below the gates are still followed by EIRENE.
- The case has the constant fast reflection of 0.1 at the walls (RINTEG), as all production runs until now. It is the same on both sides of the comparison, but the plasma is not the one with the right reflection.
- The complete run10 (all collisions, plate 74, full torus) does not close its particle balance yet; the case above does.
- Not reviewed when tagged.
