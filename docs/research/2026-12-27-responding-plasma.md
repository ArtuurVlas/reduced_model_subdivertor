# SOLPS with a plasma that responds (step 2 of the plan)
State 27 December 2026, 16:15. Work in progress; numbers of the runs that still go on are added when they finish.

## 1. First problem: run1-run10 lose particles inside the plasma equations
Fed in by puff and core must equal pumped once the plasma is steady. In the production runs it does not:

| run | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| of the gas fed in, never pumped (%) | 49 | 61 | 69 | 72 | 74 | 73 | 70 | 69 | 61 | 40 |

The plasma content is flat, so the gas is not stored. The missing amount equals the unsolved remainder of B2.5's ion continuity equation (`resco`; run1 241 of 240 A, run5 813 of 815, run9 1379 of 1358, run10 1162 of 1155).
It is 0.4 % of the recycling flux (run10: 296,000 A), but as large as the pump (1660 A), which is why it does not stand out.
Cause: one pass through the plasma equations per call of EIRENE (`b2mndt_nstg2 1`), with under-relaxation 0.15. Known: Kotov, "Particle conservation in numerical models of the tokamak plasma edge" (arXiv 1703.03733):
an ITER case with one pass has a particle error of 91.5 % and a visibly different plasma (density at the separatrix about half); with 20 passes 1.4 %. The same paper has a D-only case where one pass was good enough, so it must be checked per case.

## 2. Remedy, tested on copies of run10 (scratch, interactive session, 2 cores)
| passes per step | source scaling (`eirene_ank_mods`) | time step (s) | steps | missing D+ (A; 2866 fed in) | s per step, 2 cores |
|---|---|---|---|---|---|
| 1 (as run10) | no | 1e-5 | 150 | 1210, 1326, 1052 | 2.5 |
| 1 + second density solve | no | 1e-5 | 150 | 1054, 920, 925 | 2.6 |
| 5 | no | 1e-5 | 150 | 736, 731, 708 | 3.4 |
| 10 | yes | 3e-5 | 32 | mean 361 | - |
| 20 | yes | 1e-5 | 103 | mean 63, swings +-400 | 6.9 |
| 20 | yes | 1e-4 | 83 | mean -43, swings +-600 | 7 |

**Correction, 16:45: a small `resco` is not yet a closed balance.** Averaged over 118 steps of run10 with 20 passes and source scaling (reference_checks/particle_budget.py, real fluxes at the edge of the grid): fed in 2863 A, gone through the pump 1660, unsolved 19,
"stored" 1183 +- 86, while the content hardly changes. The loss has moved to the time-step term. Suspect: `b2mndt_var_style 4` takes the time step of a cell from the noisy source of the same step, so a rise and a fall of the density
do not weigh the same and the mean of (n - n0)/dt is not zero. Being tested with one time step for all cells (`b2mndt_var_style 0`).

The swings are the noise of EIRENE's sources from step to step (0.15-0.2 % of the recycling flux); only the mean is a loss. Kotov could not use 20 passes above 1e-6 s in the ITER case (unstable); here 1e-4 s has held for 83 steps so far.
Source scaling: `doc/Source_Scaling_in_B2.pdf`, not together with `eirene_ionising_core` (0 in these runs).

## 3. Setup
`coupling_test_inputs.py` has `RESPOND="time step,passes"`. The coupled copies were frozen twice: by the time step of 1e-12 s and by `b2news_no_solve 1` from the shielded case. A responding run needs both removed.
Inputs are then those of run10 but for these numerics, the straight slice, no plate 74 and D2-D2 collisions only.

Running (no credits): `respond_R2` = this reference with EIRENE alone; `leak/run10_closed` = run10 exactly as it was, with the balance closed. Both 1500 steps of 1e-4 s from run10's plasma; wall fluxes every 2 minutes in `coupling_test/snaps/`.

Next: E (coupled, EIRENE's collisions, tests the coupling) and S (coupled, standard model) from the end state of the reference. The gas returned at the gates is set from the particle balance: returned = (1 - p)/p x pumped, p from the solver.
With puff and core fixed, the pumped flux is fixed too; a pumping difference then shows as another neutral pressure and plasma density.
