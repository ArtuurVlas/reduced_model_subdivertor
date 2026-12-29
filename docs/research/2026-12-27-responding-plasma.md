# SOLPS with a plasma that responds (step 2 of the plan)
State 27 December 2026, 17:50. Work in progress; numbers of the runs that still go on are added when they finish.

## 1. First problem: run1-run10 lose particles inside the plasma equations
Fed in by puff and core must equal pumped once the plasma is steady. In the production runs it does not:

| run | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| of the gas fed in, never pumped (%) | 49 | 61 | 69 | 72 | 74 | 73 | 70 | 69 | 61 | 40 |

The plasma content is flat, so the gas is not stored. The missing amount equals the unsolved remainder of B2.5's ion continuity equation (`resco`; run1 241 of 240 A, run5 813 of 815, run9 1379 of 1358, run10 1162 of 1155).
It is 0.4 % of the recycling flux (run10: 296,000 A), but as large as the pump (1660 A), which is why it does not stand out.
The loss has two parts, both tested on copies of run10:
1. **One pass** through the plasma equations per call of EIRENE (`b2mndt_nstg2 1`), with under-relaxation 0.15: about 1350 A left unsolved. Known: Kotov, "Particle conservation in numerical models of the tokamak plasma edge" (arXiv 1703.03733):
an ITER case with one pass has a particle error of 91.5 % and a visibly different plasma (density at the separatrix about half); with 20 passes 1.4 %. The same paper has a D-only case where one pass was good enough, so it must be checked per case.
2. **The particle source depends on the density change of the same step.** To keep the solution stable, B2.5 rewrites a source S as S (2 - n/n0), n0 the density before the step. EIRENE's noise moves the density by some 10 % per step in the target cells, the mean of the noise
is then no longer zero, and about 1100 A disappears although `resco` is small. Done in two places, both on by default: `rf_neut(1)` = 1 (b2mod_eirene.F) and `b2srst_rf0` = 1 (b2srst.F). Turning off one of them does little. With both on 369,000 A of the source depends on the
density, with rf_neut off 258,000, with both off 25,000 (recombination and other real sinks).

## 2. Remedy, tested on copies of run10 (scratch, interactive session, 2 cores)
"Budget" = sources + core - walls - unsolved, "real" = rise of the content of the plasma; they must be equal. Fed in: 2863 A. 20 passes, 1e-4 s steps, one time step for all cells, unless given.

| settings | steps | unsolved (A) | budget (A) | real (A) | difference (A) |
|---|---|---|---|---|---|
| as run10, but 20 passes | 110 | 20-40 | 1225 | 142 | -1083 |
| + `rf_neut(1)` 1e-6 | 100 | | 1184 | 214 | -971 |
| + `b2srst_rf0` 0 | 95 | 5 | 640 | 1078 | +438 |
| same, 1e-5 s | 97 | 20 | 1098 | 1531 | +433 |
| same, 4x the particles | 76 | -35 | 403 | 552 | +149 |
| same, 16x the particles | 46 | -3 | 392 | 454 | +62 |
| **same, `eirene_underrelax` 10** | 125 | 43 | 201 | 249 | **+47 (1.6 %)** |
| both off, one pass, 1e-5 s | 250 | 1350 | -19 | 16-170 | not usable |
| `eirene_mc_linearisation` 0 (+ rf0 0) | 106 | -1529 | 3393 | 3614 | not usable: also changes momentum and heat, coldest cells from 0.2 to 0.8-2 eV |

What is left with both off comes from the noise too: a sink is taken with the density at which EIRENE computed it, and that density fluctuates. It falls with the number of particles as it should; the running mean over 10 steps does the same for free.
Standard from now on (`RESPOND` in coupling_test_inputs.py): 20 passes, `rf_neut(1)` 1e-6, `b2srst_rf0` 0, `eirene_underrelax` 10, `b2mndt_var_style` 0. About 7 s per step on 2 cores.
Checked: small `resco` is not a closed balance; compare budget and content. `b2mndt_var_style` 4 is not the cause (same loss with 0), but with it the content has no single time step, so the check needs 0. `eirene_ank_mods 1` changes nothing here.
Not looked at yet: `b2srst_rf1..3` and `rf_neut(2..4)` do the same to momentum and heat.

## 3. Setup
`coupling_test_inputs.py` has `RESPOND="time step,passes"`. The coupled copies were frozen twice: by the time step of 1e-12 s and by `b2news_no_solve 1` from the shielded case. A responding run needs both removed.
Inputs are then those of run10 but for these numerics, the straight slice, no plate 74 and D2-D2 collisions only.

Balance check on the long runs (balance_check.py): run10 with these settings 32 A difference over 195 steps, the reference 15 A over 165. A time step of 5e-4 s does not hold (2700 A).

Running since 18:15 (no credits), all from the same plasma (end of `respond_R3`, 188 steps after run10): `respond_R4` = EIRENE alone (reference); `loop_E` = coupled, EIRENE's collisions (tests the coupling);
`loop_S` = coupled, standard model. The coupled ones go in blocks of 100 steps (plasma_loop.sh). Next to them `leak/run10_bal` = run10 exactly as it was, with the balance closed. Compare only when steady: pumped = fed in and content flat.
A file `.quit` in b2mn.exe.dir stops a run and saves its end state. Wall fluxes every 2 minutes in `coupling_test/snaps/`.
### First comparison, 20:30, not steady yet (responding_compare.py; reference mean of 1 hour, coupled runs blocks 4-6)
| | reference (EIRENE) | E (our solver, EIRENE's collisions) | S (standard model) |
|---|---|---|---|
| entering the sub-divertor (1e23 D2/s) | 1.51 +- 0.01 | 1.55 +- 0.03 | 1.72 +- 0.02 |
| pumped (1e21 D2/s) | 8.04 +- 0.1 | 8.35 +- 0.1 | 8.36 +- 0.1 |
| share pumped (%) | 5.32 +- 0.07 | 5.39 +- 0.02 | 4.88 +- 0.02 |

Balance of the coupled blocks: budget and real rise within 2-14 A. `run10_bal` drifted from 13 to 600 A after 700 steps as its noise grew (126 to 700 A per step); it uses few particles. Stopped after 1318 steps, continued as `leak/run10_bal4` with 4x the particles.
So: check the balance in windows over the whole run, not once.

With puff and core fixed, the pumped flux is fixed too; a pumping difference then shows as another neutral pressure and plasma density.

## 4. State 27 December, 23:40
**Corrections to sections 1 and 2.** Gas also leaves as neutrals lost at the core boundary (run1 149 A, run10 43 A), so "never pumped" in the table means "never leaves". The loss is also there in the coupled stage: run1 and run5 repeated with their coupled settings leave 241 and 809 A unsolved.
**run10 is not solved.** With 4x the particles (`run10_bal4`, 760 steps) 3300 A leaves at first and 3130 A later, against 2865 A fed in, with an oscillation of about 47 steps; unsolved is only about 20 A. Cause unknown. The reference stays closed (differences up to 11 A over 2100 steps); it differs in collisions, plate 74 and the full torus.

**Relaxation against passes**, copies of the case `run` (puff 8e20, 429 A fed in, all collisions), `rf_neut(1)` 1e-6, `b2srst_rf0` 0, `eirene_underrelax` 10, `b2mndt_var_style` 0:

| `b2mndt_rxf` / passes | time step (s) | steps | unsolved (A) | budget - real (A) | s per step |
|---|---|---|---|---|---|
| 0.15 / 20 | 1e-4 | 68 | 11 | 1-2 | 6.9 |
| 0.5 / 5 | 1e-4 | 120 | 15 | 6-8 | 3.5 |
| 0.5 / 5 | 2e-4 | 120 | 18 | 7-9 | 3.5 |
| 0.5 / 5 | 3e-4 | 120 | 20 | 7-9 | 3.5 |

While the plasma still fills, fed in - leaving is 30-60 A more than rise + unsolved, more with a longer step. Probably the delay of the source averaging; not checked, it should vanish when steady.
`run` itself now has 0.5 / 5 and 2e-4 s and runs as job 63397205 (10,000 steps).

**Coupled comparison, close to steady** (14-15 blocks of 100 steps; reference step 2100):

| | reference (EIRENE) | E | S (standard model) |
|---|---|---|---|
| entering the sub-divertor (1e23 D2/s) | 1.61 +- 0.02 | 1.61 +- 0.02 | 1.77 +- 0.02 |
| pumped (1e21 D2/s) | 8.53 +- 0.1 | 8.63 +- 0.2 | 8.53 +- 0.1 |
| share pumped (%) | 5.30 +- 0.07 | 5.37 +- 0.02 | 4.83 +- 0.01 |

The coupling reproduces EIRENE. The standard model pumps a 9 % smaller share, so 10 % more gas enters at the same pumped flux. Densities and temperatures at the targets are still to be compared.

## 5. State 28 December, 02:35 (corrected in section 7)
**Coupled comparison, end** (18 blocks of 100 steps, last 6 averaged; reference 3300 steps):

| | reference (EIRENE) | E | S (standard model) |
|---|---|---|---|
| entering the sub-divertor (1e23 D2/s) | 1.59 +- 0.01 | 1.58 +- 0.02 | 1.75 +- 0.01 |
| pumped (1e21 D2/s) | 8.41 +- 0.09 | 8.52 +- 0.09 | 8.48 +- 0.04 |
| share pumped (%) | 5.29 +- 0.05 | 5.39 +- 0.01 | 4.84 +- 0.01 |
| mean plasma density in the two divertor regions, against the reference | 1 | 1.003, 0.995 | 1.024, 1.022 |
| Te there (density-weighted) | 1 | 1.006, 1.009 | 0.986, 0.993 |

So the plasma compensates the smaller share almost completely: 10 % more gas through the gates, but only 2 % more plasma density in the divertor. One case and one pump setting; end states are single states, not time averages.

**Correction on "unsolved" (`resco_reg`).** In job 63397205 (`run`, rxf 0.5, 5 passes, 2e-4 s) it grows from 10 to 764 A in 4200 steps, but it is not a loss there: fed in - leaving - measured rise of the plasma is 55 A at first and 35-39 A later. It is 0.4 % of the ionisation source, which grows from below 81 to 193 kA. Why it grows is not known. Judge the balance by fed in - leaving - rise.
The remaining 35-55 A follows the growth of the ionisation source per step (ratio 1.3-1.6), as a delay of the averaged sources would give; not proven, must vanish when steady.

**The balanced plasma of `run` is another one.** After 0.85 s: midplane density 1.0 -> 2.2e19, Te there 151 -> 113 eV, outer target Te 12.5 -> 1.5 eV, still changing. The core alone feeds in 298 A and the puff 128 A; the old state let only 258 A out, so less than the core alone.

## 6. State 28 December, 15:00: the balance of `run` closes
Job 63397205 ended normally (10,000 steps of 2e-4 s, 2 s of plasma time, 6.7 h). Mean over 1000 steps, in A:

| steps | in | out | stored | gap | `resco_reg` |
|---|---|---|---|---|---|
| 0-999 | 425 | 251 | 122 | 53 | 128 |
| 2999-3999 | 426 | 262 | 127 | 38 | 717 |
| 5999-6999 | 428 | 352 | 59 | 17 | 816 |
| 7999-8999 | 429 | 411 | 13 | 6 | 834 |
| 8999-9999 | 429 | 420 | 7 | 2 | 797 |

The gap falls together with the growth of the ionisation source and vanishes with it, as expected from the delay of the averaged sources. `resco_reg` stays at 800 A while nothing is lost, so it is no measure of the balance; why it is that large is not known.
Plasma, start -> end: midplane density 1.04 -> 2.70e19, midplane Te 151 -> 106 eV, outer target density 1.2 -> 10.9e20, outer target Te 12.5 -> 0.8 eV. Midplane density still rose 0.6 % in the last 1000 steps.
One case only. run10 (20 times the puff) is still open.

## 7. Corrections after the review (28 December, evening)
Reviewer: the solver is unchanged and the flux numbers come out again. Where this differs from sections 4 and 5, this holds.
- **"Entering" is no independent test.** The loop scales the returned gas to pumped = fed in, so entering = needed / share. Independent: the share, the split over the gates, the plasma. Up through gate 1 / 2 (1e22 D2/s): reference 7.96 / 7.10, E 7.92 / 7.02, S 8.49 / 8.17.
- **Plasma as averages instead of single end states** (loops last 600 steps, reference last 1200): density E 1.010, 1.008 and S 1.037, 1.028; Te E 0.999, 1.001 and S 0.980, 0.990. So S makes the divertor 3 to 4 % denser, not 2 %.
- **The loops are not steady:** density per block over the last 6 falls from 1.026 to 1.001 (E) and from 1.043 to 1.030 (S).
- **E's share is 1.5 to 1.9 % above the reference**, 2 to 3 standard errors, the same sign as the +1.4 % of the frozen loop. Error of the loops' share about 0.02, not 0.01 (blocks are correlated).
- **Cause of the smaller share:** the collision model, 9.4 to 10.0 % with the same inflow; the form of BGK, not the viscosity.
- **Targets** were announced in section 4 and are still not compared.
- **Section 6:** of the 420 A that leaves `run`, 52 A crosses the core boundary as atoms and vanishes there (`eirene_ionizing_core` 0); only 368 A is pumped.
- `responding_compare.py` now also averages 11 copies of the last snapshot (the copying went on after the run had ended). The numbers above do not contain them.

## 8. Reflection and the core boundary (28 December, copies of `run`, 2e-4 s)
The production runs use a constant fast reflection of 0.1 (`RINTEG`, `EINTEG`, `ERMIN` 0.1) instead of TRIM (0, 0, 1.0).
- **TRIM from the dense end of `run`:** strike point 0.8 -> 1.7 eV, highest Te at the outer target 11.5 -> 31 eV.
- **TRIM from the old attached plasma empties it:** 500 to 600 A of atoms vanish at the core boundary, more than the 429 A fed in. With `eirene_ionizing_core` -1 they come back as ions and the plasma fills again.
- **TRIM and -1, after 0.3 s, from the attached / dense start:** midplane density 0.73 / 3.2e19, highest target Te 87 / 28 eV, pumped about 300 A in both, gap about 20 / 25 A. Not steady; not clear that both go to the same plasma. Continued for 1.4 s.

## 9. TRIM and the core boundary: `run` done, run10 settles (29 December, 03:30)
**`run`** (puff 8e20, TRIM, `eirene_ionizing_core` -1, minimum Te and Ti 0.1 eV, 2e-4 s, 5 passes, rxf 0.5, sources averaged over 10 steps). Section 8 left open whether two plasmas exist: they do not. The attached and the dense start go to the same one (after 1.5 s 3.2e19 and rising, against 3.4e19 and steady).
Job 63407555, 1000 steps from the steady state: in 487, out 467, stored 19, gap 2 A (in and out contain about 60 A of atoms that enter the core and come back as ions). Midplane 3.44e19 and 100 eV, outer strike point about 0.9 eV, highest target Te 24 eV.

**run10** (puff 1.6e22), scratch copies with the same settings. What decides is the moving average of EIRENE's sources (`eirene_underrelax`):

| steps averaged | result |
|---|---|
| 10 | swings with a period of 45 to 50 steps that grow; particles of keV near the outer target from step 667, stuck at step 669 |
| 0 | runs away: 6200 A out against 2874 A in at steps 599 to 669 |
| 3 | settles after about 700 steps; the pumped flux still swings by about 270 A (rms), not growing |

The period is the same number of steps with 1e-4 s (section 4: 47), so it belongs to the delay of the average and not to a time in the plasma.
From the settled state, all with 3 steps averaged:

| variant | steps | gap (A) | midplane density (1e19) |
|---|---|---|---|
| 2e-4 s, 5 passes | 350 | -93 | 4.8 |
| 4 times the particles | 350 | -60 | 4.7 |
| 1e-4 s | 500 | -45 | 4.7 |
| 10 passes | 400 | -59 | 4.8 |

Uncertainty about 25 A each (estimate). So 2 to 3 % more leaves than enters in all of them (2890 A in); before it was 10 to 16 %. The cause of the rest is not known; the plasma hardly depends on it. Not tested: 3 steps in `run`, puffs in between, a long run.
