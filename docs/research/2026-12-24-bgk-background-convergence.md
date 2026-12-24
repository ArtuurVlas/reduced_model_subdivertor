# Is the BGK background of the EIRENE runs with collisions converged?

Independent check, 2026-12-24. Scripts in reference_checks/: bgk_background_convergence.py (run.log), bgk_background_snapshots.py (fields), noise_bias.py.

**Yes for all eight runs, if the right number of first iterations is left out.** Exception to watch: with hot inflow the gas temperature needs
about 35-40 iterations at Kn 2.5, so only the last 16 of that run are usable. The differences with the solver (0.0015 / 0.0035 / 0.0075)
are 15 to 200 times the uncertainty: they do not come from an unconverged background.

## Result per case
Iterations count from 1; iteration 1 has no collisions yet. Error = one sigma, correlation between iterations included.
"Fit": iterations after which the leftover of the start is below 0.2 x the error of the mean.

| Case | its | left over per it. | fit | leave out | pumped | gate 1 | gate 2 | converged |
|---|---|---|---|---|---|---|---|---|
| Kn 30 | 51 | 0.3 +- 0.15 | 3 | 10 | 0.36161 +- 0.00003 | 0.34260 +- 0.00003 | 0.29579 +- 0.00003 | yes |
| Kn 10 | 51 | 0.4 +- 0.13 | 3 | 10 | 0.36433 +- 0.00005 | 0.34125 +- 0.00004 | 0.29442 +- 0.00004 | yes |
| Kn 5 | 51 | 0.15-0.35 | 3 | 10 | 0.36869 +- 0.00004 | 0.33880 +- 0.00004 | 0.29250 +- 0.00005 | yes |
| Kn 2.5 | 51 | 0.32 | 5 | 10 | 0.3769 +- 0.0001 | 0.33395 +- 0.00006 | 0.28919 +- 0.00005 | yes, see below |
| Kn 1 | 101 | 0.65 | 13 | 20 | 0.3957 +- 0.0001 | 0.32322 +- 0.00005 | 0.28113 +- 0.00004 | yes |
| Kn 0.5 | 201 | 0.76 and 0.86 | 35 | 40 | 0.41366 +- 0.00004 | 0.31394 +- 0.00004 | 0.27240 +- 0.00004 | yes |
| 2.5 hot walls | 51 | 0.52 | 4 | 10 | 0.34393 +- 0.00005 | 0.35496 +- 0.00004 | 0.30110 +- 0.00003 | yes |
| 2.5 hot gas | 51 | 0.61 and 0.888 | 42 | 35 | 0.4904 +- 0.0002 | 0.2721 +- 0.0001 | 0.2375 +- 0.0001 | only just |

Hot gas: leaving out 35 instead of 42 costs at most 0.0001 (included in the error); a fit of the decay gives 0.4902-0.4904 as the limit.

## 1. Is the background passed on? Yes, without averaging
- modbgk.f, SELF_COLLISION: after each EIRENE call n, v and T of the background become exactly those of the D2 just computed. The averaging
  factor in the code (A_ROBIN) is not used; `eirene_underrelax` and `b2mndt_av` are 0 in b2mn.dat.
- The alarming messages "NO ITERATION DATA WILL BE STORED ON FORT.13" and "NFLA_VIRT COULD NOT BE READ" are harmless: they are about the extra tables
  for collisions between different species. The record with T, n, v is written and read before them (wrplam_shrt.F).
- "BGK iteration skipped for this IPLS" is for D atoms, which do not exist in these runs. The one that counts is D2(B), IBGKM 112.
- Proof from the runs: iteration 1 gives the collisionless fractions; copies of fort.13 taken while the hot runs ran show that (field of iteration k-1) - (field of k)
  equals the change EIRENE prints (RESDEN) within 1.5 % for all 64 pairs. So each iteration uses the field of the one before.
- Every iteration has its own random seeds (clock time), all different within a run. So the scatter is real noise.

## 2. From when is it stationary?
- Change of the density per iteration (RESDEN / total) falls from 0.5-9 % to a floor of 0.24 % (Kn 30) to 0.31 % (Kn 0.5). Pure noise, estimated from the runs without
  collisions (1e8 particles, scaled to 2e6): 0.23-0.25 %. First and second half of the floor agree within 3 % in the 300 K cases.
- Drift over the remaining iterations: no fraction beyond 1.7 sigma, density in 7 separate cells per case: largest 2.0 sigma of 42 tests. Normal for chance.
- Successive iterations are correlated at low Kn (0.5 at Kn 1 and 0.5; about 0 at Kn 10 and 30). Scatter / sqrt(N) is too small by a factor 1.1 (Kn 30) to 2.4 (Kn 1).
- Kn 2.5: the pumped fraction falls by 0.0005 +- 0.0003 over 41 iterations (1.7 sigma). No known cause: leftovers decay with 0.32 or, for the temperature, 0.89
  per iteration, so they are gone. Hot walls at the same Kn show no such trend. I treat it as chance; hence the wider 0.0001.
- b2time.nc holds only plasma quantities at 6 times: no use here.

## 3. Fields, cell by cell
- **After a run this cannot be checked from the files.** fort.13 is overwritten with the output of the last iteration: it equals fort.46 to 8 digits in all six
  finished cases. A comparison of the two looks perfect and says nothing.
- What was possible: RESDEN and RESENE (sums over all 1301 cells) for all cases, and copies of fort.13 of iterations 19-51 of the two hot runs, made while they ran.
- Hot walls, background used against field produced (rms per cell): n 0.32 %, v 2.2 m/s in both directions, T 1.5 K. Noise alone gives 0.32 %, 2.2 m/s, 1.6 K.
  Trend per cell compared with noise (z^2, 1 = noise only): n 1.07, vR 1.12, vZ 1.09, T 1.31. T has a small remainder, 0.3 K at most.
- Hot gas, iterations 17-51: z^2 = 45 (n), 10 and 13 (v), 90 (T): clearly still changing in that window. The mean energy per molecule (as temperature) climbs from 363 K
  to 414.3 K, limit 414.5 K. At iteration 12-20 the fractions already looked flat (0.4922) while they were still 0.002 too high.
- Not possible: cell by cell v and T for the six 300 K cases. EIRENE's printed momentum residual (RESMOM) is always 0, it was never programmed. The summed momentum
  (from RATM) and energy show no drift. A 300 K inflow between 300 K walls also leaves little to converge: 0.4-0.8 K.
- fort.46 is one single iteration, so its noise per cell is 0.23 % in n, 1.6 m/s in v and about 1 K in T (measured at Kn 2.5, hot walls).

## 4. Bias from noise in the background: negligible
- Estimate: effects go with the noise squared, 5e-6 (typical cell) to 5e-5 (worst cell). T comes out too low by m var(v) / 3k = 0.001 K, at most 0.004 K.
- Test with our own Monte Carlo at Kn 1 on a 15 mm mesh: 3200 particles per iteration (625 times the noise squared of EIRENE) gives 0.39633 +- 0.00023, 32000 gives
  0.39633 +- 0.00025. No difference, so the bias at 2e6 particles is of the order of 1e-6 or less. Not tested at Kn 0.5.

## 5. The slow part is the temperature
Leftover per iteration for the mean gas energy: about 0.8-0.9 at Kn 2.5 (0.888 in the hot gas run), 0.82-0.87 at Kn 1. At Kn 0.5 it wanders by 0.1 K with a memory of tens of
iterations. For 300 K cases this moves the pumped fraction by less than 0.0001. **For hot inflow it does matter, and lower Kn will be slower**:
do not judge by the pumped flux or RESDEN, but by RESENE TOT / RESDEN TOT (energy per molecule), which has hardly any noise (0.03-0.1 K).

## More iterations or particles?
- 300 K and hot walls: no, nothing that matters would change. If the 0.0005 trend at Kn 2.5 should be settled: 50 more iterations of that case.
- Hot gas: usable to 0.0002. 50 more iterations would bring it to about 0.00005. For hot inflow at Kn 1 or lower plan well over 100 iterations and check the energy.
- For field comparisons average fort.13 over many iterations (copy it during the run) instead of using the last fort.46.

## Compared with the earlier statements
- Pumped fractions confirmed: largest change 0.00005 (Kn 1: 0.39565 instead of 0.39570).
- "Converges in 3-6 iterations, about 10 at Kn 1": right for Kn 2.5 and up; 13 at Kn 1; **35 at Kn 0.5** (pumped 20, gate 2 35). With 10 left out Kn 0.5 is 0.0001 too low.
- "Error of the mean below 0.00005": right for Kn 30, 10, 5, 0.5; **about 0.0001 at Kn 2.5 and Kn 1**.
- iteration_scatter.py uses scatter / sqrt(N) and always leaves out 10: not enough for Kn 0.5 and for hot inflow.
- Not checked here: whether EIRENE's model itself is right (cell size, collision rate). Our Monte Carlo at Kn 1 with 15 mm cells gives 0.3963, close to EIRENE's 0.3957
  and not to the solver's 0.399, which agrees with the earlier finding that the cell size explains most of the gap.
