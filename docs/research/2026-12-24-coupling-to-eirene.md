# Coupling the reduced model to EIRENE (first notes, 2026-12-24)
Rule: the Eirene module in solps-iter is not changed. Everything below is meant to go through input files; none of it has been run in EIRENE yet.

## User's idea: trace in EIRENE to the first wall hit, then hand over to the reduced model
**Without collisions this is exact.** Walls re-emit diffusely, so a molecule forgets where it came from. The chance that a molecule which hits
panel i ends in the pump, or goes back through gate 1 or 2, is a fixed table: geometry, pump capture and gates only, not density, temperature or
drift of the inflow. Checked (reference_checks/first_hit_table.py, 233 panels, table in 2 ms from the view factor matrix of 2.3 s):
| Inflow | view factor model | same table x first hits per panel | first hits only per straight wall piece (24) |
|---|---|---|---|
| 300 K | 0.36054 | 0.36054 | 0.36485 |
| 1500 / 1000 K, drifting | 0.37514 | 0.37514 | 0.37875 |

Advantage over a hand-over at the gate: no assumption about the velocities at the gate, EIRENE does the first flight itself.
Input files only: sub-divertor walls that absorb everything (RECYCT = RECYCF = 0) give the first hits per surface in the pumped flux table;
the returning gas is a surface source on the gates. The walls have to be split finely enough (last column: 24 pieces give +0.004).

**With collisions** a molecule can collide before the first wall, and it feels all the others: no fixed table. Hand over at the gates, let
collisions/dvm.py do the whole sub-divertor (2-17 s), repeat. For a frozen gas background the response is linear again (as in EIRENE's own BGK iteration).

**Atoms.** In the SOLPS runs 1-10 an estimated 55-80 % of the particles arriving at the gates are D atoms (2026-12-24-eirene-gate-interface.md, section 5, under
review); the reduced models only know D2. The hand-over at the wall solves this: EIRENE follows the atoms, they recombine at the wall, and the D2 that is set free there goes to
the reduced model (dvm.solve(..., released=flux per panel)). Not included then: collisions between D and D2.

## Which Knudsen number
- EIRENE stops an atom at a charge exchange when mean free path / length < a set limit; length = one fixed number (L_MACRO)
  (Eirene/src/particle-tracing/eirmod_collide.F, "CONDENSATION"). B2.5 has the same choice per wall face with a blend between two limits, and prints the
  versions with the gradient length of Ti and ne next to it, but decides on L_macro (B2.5/src/modules/b2mod_recycle.F, "compute Knudsen number").
- Gradient length: Kn = (mean free path / Q) |grad Q|, Q = density, temperature, speed; limit about 0.05 (Bird, Boyd; search results only, papers not read).
  It says when a *fluid* model fails. It cannot tell that a gas is free-molecular: at uniform temperature it is 0 at any density.
- For "are collisions negligible": mean free path / size of the space. Own results (300 K): the view factor model is off by 0.3 % at Kn 30, 1.1 % at 10, 2.2 % at 5
  (Kn with the 45 mm gap).
- A switch per particle is not needed: the collision solver goes over into the view factor model at high Kn, and costs seconds.

## What EIRENE can report at a surface (manual, block 10, additional spectra; chap2b10.tex)
Incident flux and energy flux per energy bin, per species, and the angle of incidence (histogram of the cosine; the Legendre series does not work from the
JSON input, see 2026-12-24-eirene-gate-interface.md). Not: emitted flux, nor the direction along the surface. So density, temperature and drift normal to the gate can be had from input settings alone.

## Tests of the hand-over, without EIRENE (collisions/coupling.py)
**First hits per EIRENE surface** (58 surfaces of 2-5 cm; first_hit_eirene_surfaces.py), five inflows: pumped fraction off by 0.0006-0.0019, returned
fractions by at most 0.0027. The existing surfaces are fine enough.

**Gas at the gates described by a few numbers** (gate_exchange.py). True inflow: cold and hot gas together, at rest or with drift. Largest error of the pumped fraction,
Kn 2.5 and 0.5:
| Handed over per gate | at rest | with drift |
|---|---|---|
| flux, speed through the gate, energy | 0.009 | 0.025 |
| + speed along the gate | 0.009 | 0.008 |
| + energy spectrum (as sum of Maxwellians) | 0.0014 | 0.006 |

**Number of rounds** (exchange_rounds.py). Stand-in for the plasma side: it sends a fixed share of the returned gas back in. Rounds until the pumped flux is within 1 %:
| Share sent back (Kn 2.5) | plain repetition | with the earlier answers extrapolated (Anderson, depth 2) |
|---|---|---|
| 0.3 | 3 | 3 |
| 0.6 | 6 | 3 |
| 0.9 | 9 | 3 |

Kn 0.5 with share 0.6, extrapolated: 3. Idealised: no noise, and the plasma itself does not change. JET needed two rounds.

## Next
1. Test in EIRENE without collisions: absorbing sub-divertor walls -> table -> returned fluxes, against the finished nocoll runs. Needs a job (ask).
2. The same with collisions, joined at the gates. Number of rounds: exchange_rounds.py (stand-in for the plasma side).
3. What EIRENE's input can report and accept at a gate: 2026-12-24-eirene-gate-interface.md (separate agent).

## First run with EIRENE itself (2026-12-24, reference_checks/coupling_test_*)
EIRENE runs on the interactive session: b2mn.exe directly, in a copy of the case in scratch, 4 local processes, no Slurm job and no credits. 3e6 particles take 3 minutes.
Copy of shielded_kn2p5_nocoll; the original is only read, the Eirene module is untouched, only input files differ.
- **First hits + table** (sub-divertor walls and gates absorb everything): pumped / gate 1 / gate 2
  | | pumped | gate 1 | gate 2 |
  |---|---|---|---|
  | EIRENE with normal walls | 0.36045 | 0.34308 | 0.29647 |
  | EIRENE to the first hit + table, even spread per surface | 0.36196 | 0.34235 | 0.29569 |
  | the same, spread within a surface from the view factor model | 0.36055 | 0.34284 | 0.29661 |

  The even spread was expected to give 0.3619. `exit_table(..., hits=)` takes the expected spread; the inflow of every gate needs its own stratum for that.
- **Returned gas** (stratum 6, SORIFL 2000 on gate 1): starts towards the plasma, nothing arrives below the gates. Of 8e20 D/s, 1.1e20 comes back to gate 1 as D atoms and 0.05e20 as D2 (in D/s). (Done with the wrong plasma side, see Corrections.)
- Bug found by the reviewer and fixed: return_sources mixed up the energies when a gate is split into pieces (T of thousands of K). Earlier numbers used one piece and stand.

## Closed loop without collisions (cases "open" and "loop", coupling_loop_compare.py)
- Open gates, plasma on and frozen. EIRENE follows D everywhere and D2 above the gates; below, D2 is taken out at its first wall hit and the exit table takes over.
- EIRENE is linear for a frozen plasma, so one run is enough: first hits from the plasma, and from one unit of D2 returned through each gate; a 2 x 2 system gives how much goes round. No iterations.
- First pair of runs (4e5 particles per stratum): pumped D2 1.285e21 (coupled) against 1.289e21 molecules/s (EIRENE alone). Noise: repeats running.
- By particles, far more D than D2 goes down through the gates here (1.4e22 against 1.6e20 per s): most D2 below the gates is made there by D at the walls.

## Plan: closed loop with collisions
1. The hand-over moves from the first wall hit to the gate and to the place where D2 is born, as molecules now collide on the way:
   - gates let D through and absorb D2 (per species: TRANSP 1 for D, 0 for D2 with RECYCT 0; surface 74 already uses TRANSP) **[to be tested]**;
   - D2 made by D at the walls = (arriving - leaving D) / 2 per surface, less what the pump takes of D: input `released` of dvm.solve;
   - EIRENE still follows that D2 to its next hit. What reaches the gates that way is counted there together with the D2 from the plasma. Its amount is known from the
     view factors (released x F to the gate), so it can be subtracted.
2. dvm.solve(gates = D2 from the plasma, released = D2 from D) gives pumping and the returned gas; `return_sources` turns that into strata 8 and 9.
3. Not linear any more in the gas below the gates, but EIRENE's part still is: keep EIRENE's response to one returned unit and iterate dvm only, 3-5 rounds of seconds.
4. Reference: EIRENE with BGK collisions and open gates, iterated on the interactive session. Its mesh error (0.001-0.007 in the pumped fraction) has to be kept in mind.
5. Missing in both: collisions of D with D2 (13-29 times longer mean free path or more, see the atoms note).

## Corrections (2026-12-24, 21:30)
- **Too dense by about 14.** The shielded cases are a 1 m straight slice (NLTRZ, ZAA 100 cm); the production runs are the full torus (NLTRA, ZAA 360). The closed-loop test puts the plasma
  sources of the whole torus into the 1 m slice. Both sides do the same, so EIRENE alone against coupled stays a fair test, but Kn 2.4 there is not a real density.
- **Wrong plasma side in the first closed-loop runs.** The file eirene_physics_model_nocollisions has no BGK reaction; EIRENE then keeps one ion temperature for all 5 background species
  (NPLSTI = 1) and the plasma side changes: about half the D hits (that the empty species spoil D+ is a guess, cause not traced). Again the same on both sides. Now the D2-D2 reaction stays in, with rate 1e-12 for "no collisions". The shielded results do not depend on it.
- **Repeats need another seed:** EIRENE gives the plasma strata fixed seeds. REPEAT=1, 2, ... shifts ERMIN by 0.3 % so that the histories run apart.
- Hits within a surface now spread as the D2 from the walls flies: pumped D2 +0.08 % against EIRENE (first pair, wrong plasma side) instead of -0.29 %.

## Which regime are the production runs in? (real_cases_regime.py, real_cases_collisions.py)
Gas below the gates, from fort.46; walls 812 K, pump 5 % (surface 103). Collisions switched on in our solver, sources from fort.44, density matched without collisions:
| Run | mean n D2 [m^-3] | Kn = 9e19 / n | D share of the wall hits | D2 pumped | up through gate 1 / 2 |
|---|---|---|---|---|---|
| run1 | 2.8e18 | 33 | 0.23 | +0.1 % | +0.3 / -0.4 % |
| run5 | 5.7e18 | 16 | 0.19 | +0.5 % | +0.4 / -0.6 % |
| run8 | 1.2e19 | 7.8 | 0.17 | +0.9 % | +0.7 / -0.9 % |
| run9 | 2.1e19 | 4.4 | 0.18 | +1.8 % | +1.2 / -1.3 % |
| run10 | 3.9e19 | 2.3 | 0.13 | +1.9 % | +1.0 / -1.5 % |

Check: hits on the pump without collisions agree with EIRENE within 8 %. Estimate only: the D2 coming down is spread evenly over both gates at 900 K, and these runs have the fixed 10 % reflection.
**Withdrawn (22:00): "collisions change at most 2 %".** The assumed 900 K is wrong and decides the answer (reviewer, run10: -10 % at 300 K, +15 % at 3000 K). In a copy of run10 with counting
gates the D2 coming down has a mean energy of 2kT with T about 7000 and 9600 K (gates 1, 2). EIRENE itself with and without collisions on run10: see "Real case" below.
Kn here is for 300 K gas; at the 900-1060 K of these runs the mean free path is 1.7-1.9 times longer (run10: Kn about 4).

## With collisions, against EIRENE itself (right plasma side, still about 14x too dense)
EIRENE alone with D2-D2 BGK collisions and open gates (case open_coll, 50 iterations, 10 left out, 14 minutes on 5 cores), per D2 molecule made or coming down below the gates:
| | pumped | up gate 1 | up gate 2 |
|---|---|---|---|
| EIRENE, no collisions (3 runs) | 0.303 | 0.352 | 0.345 |
| EIRENE, collisions | 0.3167 +- 0.001 | 0.3665 +- 0.001 | 0.3187 +- 0.001 |
| our solver, same gas going in, D2 from above at 2900 K | 0.3148 | 0.3663 | 0.3188 |
| the same at 1000 K / 5000 K | 0.3007 / 0.3222 | 0.3762 / 0.3607 | 0.3231 / 0.3170 |
| the same at 2900 K with Shakhov instead of BGK | 0.3044 | 0.3720 | 0.3236 |

- **Withdrawn: "below the gates the solver agrees at 2900 K".** The measured D2 coming down has a mean of 3.9 / 3.3 eV: about 80 % cold gas and 20 % hot molecules with a mean of 13 eV, up to a few
  hundred eV. 2900 K matched by accident. With the measured spectrum: pumped 0.317, up 0.359 / 0.324 (EIRENE 0.3167 / 0.3665 / 0.3187), but 0.314-0.322 depending on where cold and hot are split, as
  seven times more gas goes up through the same surface. The closed loop has no such choice.
- EIRENE needs its collisions above the gates too (twice as much D2 falls back through gate 1): coupling_iterate.py.
- BGK against Shakhov: a factor 3 in the effect of collisions when hot D2 meets cold gas (at 2900 K; to be redone with the spectrum). Agreement with EIRENE is then not agreement with real D2.
- Without collisions, two pairs with 4e5 particles: pumped -0.04 +- 0.65 %, up gate 1 +0.0 +- 1.2 %, gate 2 +0.2 +- 0.5 % (coupled minus EIRENE alone). All five pairs: -0.8 +- 0.9, -0.4 +- 0.4, +1.7 +- 0.7 %.
  The +2.7 % at gate 2 of the first three pairs was mostly noise.
- Fixed: dvm.solve gave NaN for inflow above about 5000 K (exp(c^2) overflowed); its speed points now resolve cold and hot gas together.
- EIRENE's spectra: the last bin is printed per eV of a width that is not printed; take it from the printed integral (coupling_spectrum.py). It held 1 % of the D2 and 30 % of the energy.

## Real case: run10 in EIRENE itself, with and without neutral collisions (real_case_inputs.py, real_case_compare.py)
Copy of run10 in scratch, plasma frozen, 6 x the particles, gates that only count. The copy gives run10's own pump hits back (1.02e23 against 1.01e23 per s). Change against no neutral collisions at all:
| | D2-D2 off, the others on | all on |
|---|---|---|
| D2 hits on the pump | +16 +- 2 % | +31 +- 2 % |
| pump hits per D2 made or coming down | +12 +- 2 % | +27 +- 2 % |
| D2 down through gate 1 / 2 | +45 / +5 % | +66 / -2 % |
| D hits below | -6 % | -9 % |

- Neutral collisions matter in run10, and about half of it comes from collisions of D with D2 (and D with D), not from D2 with D2. A model with only D2-D2 collisions gets about 12 of the 31 %.
- The D2 coming down has a mean energy that belongs to 8000-9500 K (energy / 2k).
- The error bars come from the scatter between iterations; the plasma strata repeat their random numbers, so the true error is larger.
- EIRENE uses BGK, which exaggerates the effect of hot D2 in cold gas (audit, section 5). So 31 % is EIRENE's answer, not that of real D2.

## Closed loop with EIRENE's collisions above the gates (coupling_iterate.sh, five rounds)
Settled after two rounds. Three independent pairs with 3e5 particles (coupling_repeats.sh), per D2 made or coming down, +- from the scatter between the pairs:
| | pumped | up gate 1 | up gate 2 |
|---|---|---|---|
| EIRENE alone | 0.3161 +- 0.0008 | 0.3637 +- 0.0005 | 0.3186 +- 0.0013 |
| EIRENE + our solver (BGK, EIRENE's rate) | 0.3119 +- 0.0005 | 0.3647 +- 0.0002 | 0.3231 +- 0.0005 |
| difference | -1.3 +- 0.3 % | +0.3 +- 0.1 % | +1.4 +- 0.4 % |

**Cause found (reviewer, 2026-12-25): two approximations in our own scripts, not the collision model.**
1. The D2 that EIRENE itself sends up was taken at 300 K. Measured (energy going down minus energy of the signed spectrum): 440-515 K. EIRENE's own collisions heat it.
2. The sum of Maxwellians followed the flux per energy bin only and lost 21-29 % of the energy. Now flux and energy per bin are both fitted, and the totals are kept (maxwellians_from_spectrum, energy=).
Both use measured data only; nothing is tuned. The speeds now reach 150 000 K (28 points; 400 000 K gives the same).
| model side of the same three pairs | pumped | up gate 1 | up gate 2 |
|---|---|---|---|
| corrected | 0.3162 +- 0.0004 | 0.3621 +- 0.0002 | 0.3217 +- 0.0006 |
| difference with EIRENE alone | +0.0 +- 0.3 % | -0.4 +- 0.2 % | +1.0 +- 0.5 % |

EIRENE run again with the corrected returned flow, three times (coupling_repeats_loop.sh, scratch rep_energy):
| | pumped | up gate 1 | up gate 2 |
|---|---|---|---|
| EIRENE alone | 0.3161 +- 0.0008 | 0.3637 +- 0.0005 | 0.3186 +- 0.0013 |
| **EIRENE + our solver** | **0.3161 +- 0.0002** | 0.3621 +- 0.0002 | 0.3218 +- 0.0004 |
| difference | 0.0 +- 0.3 % | -0.4 +- 0.1 % | +1.0 +- 0.4 % |

The flow it asks EIRENE to return (2.312e21 and 1.702e21 per s, on average) is what it got (2.305e21, 1.693e21) within 0.5 %: settled. What is left is a small shift from gate 1 to gate 2, cause open
(not looked at: angles and place along the gate of the D2 coming down). This says that the coupling is right, with EIRENE's own BGK model on both sides. It does not say that BGK is right for hot D2: see the note on hot molecules.

## Switch for the collisions (2026-12-25, user: "keep ES-BGK and build the collision switch")
`collisions/model.py`: `solve(..., collisions="eirene" | "real" | "none")`, default "real" since 2026-12-27 (before: "eirene"). The coupling scripts take it from the environment: `COLLISIONS=real`.
- **eirene:** BGK with EIRENE's rate, now the full formula from xstel.f instead of a constant: exp(-20.945) T^0.25, for D2 at half the temperature and not below 0.1 eV, so constant up to 2300 K. No earlier result changes.
- **real:** ES-BGK with the measured viscosity, hot gas in temperature groups. **none:** the view factor model.
- All three give what goes up through every gate by direction, speed and energy, so `return_sources` works with each. `start=` an earlier result keeps its number of groups: no jump (0.1-0.2 %) when the inflow wavers around 424 K.

One saved EIRENE round (coupling_test/iter1/r2, same input for all three; the density there is about 14 times too high, see Corrections):
| | pumped | up gate 1 | up gate 2 | temperature handed back, gate 1 / 2 | time |
|---|---|---|---|---|---|
| eirene | 0.3146 | 0.3617 | 0.3237 | 460 / 428 K | 8 s |
| real | 0.2931 (-6.8 %) | 0.3747 | 0.3322 | 328 / 295 K | 87 s |
| none | 0.2971 (-5.6 %) | 0.3521 | 0.3508 | 260 / 245 K | 6 s |

EIRENE's collisions give the energy of the hot molecules to all the gas, so it comes back 130 K warmer than with real D2.
The saved return.txt of that round (2.306e21) is older than the correction of the inflow (d456b45); the switch is not the reason that it is now 2.287e21 (the old constant rate gives the same).

### Full loop with real D2 below the gates (2026-12-25, 14:15-14:46, local processes, no job)
Four short rounds (6e4 particles), then three repeats with 3e5 particles and the same histories as the control (rep_energy: the same loop with EIRENE's collisions). coupling_real_against_eirene.py; +- from the scatter between the repeats.
| | EIRENE's collisions | real D2 | change |
|---|---|---|---|
| pumped, per D2 made or coming down | 0.3161 | **0.2943 +- 0.0001** | **-6.9 %** |
| up gate 1 / gate 2 | 0.3621 / 0.3218 | 0.3764 / 0.3293 | +4.0 / +2.3 % |
| pumped per second | 2.674e21 | 2.538e21 | -5.1 % |
| handed back to EIRENE, gate 1 / 2, per second | 2.312e21 / 1.702e21 | 2.488e21 / 1.814e21 | +7.6 / +6.6 % |
| its temperature, gate 1 / 2 | 464 / 383 K | 331 / 287 K | |
| D2 coming down again, gate 1 / 2 | 5.35e20 / 5.26e20 | 6.26e20 / 5.80e20 | +17 / +10 % |

- **Settled:** after the first round the pumped fraction stays within 0.2928-0.2952. What the model wants to return is 0.9 / 1.7 % below what EIRENE was given in the repeats (the last short round was a bit high): the effect of that on the fractions is not measured.
- The loop makes the difference in pumped molecules smaller, -5.1 % against -6.9 %: more D2 goes up, so more comes down again.
- **What this is:** the effect of the collision model below the gates. EIRENE keeps its own collisions above them, so the loop is not real D2 everywhere, and there is no reference for this number from EIRENE. The gas here is about 14 times denser than in the production runs (Corrections above).
- The model side takes about 90 s per round, EIRENE 6 minutes on 4 cores with 3e5 particles.

## At the density of the full torus and at that of run10 (2026-12-25, 17:38-19:27, local processes, no job; user: "yes, repeat the EIRENE comparison at the real density"; reviewed)
**How.** The tests above put the sources of the whole torus (14.18 m, mean over the walls below the gates) in a slice of 1 m. With a frozen plasma the gas is linear but for its own collisions, so a collision rate times x is the same as
all sources and densities times x. `RATE=x` sets FREACM of D2-D2 in EIRENE's input; coupling_iterate.py takes x from rate.txt and scales the flows for our solver. Nothing else differs. coupling_density.sh does the whole series:
EIRENE alone, loop with EIRENE's collisions, loop with real D2; settled first, then 3 repeats each with 3e5 particles and 6 iterations.
- x = 0.0705 (1 / 14.18): 5.3e18 /m3, Kn 17: the test on the full torus.
- x = 0.55: 3.9e19 /m3, Kn 2.3: the density of run10, the densest run. Only its density: plasma, wall temperature and pump are those of the test.
- **Still not the collisionality of a production run** (reviewer): with 300 K walls the gas is at 320-345 K, in the runs at 900-1000 K. By n / sqrt(T) the thin test is 3.5 times as collisional as the run with the same plasma ("run",
  2.6e18 /m3 at 905 K), the dense one 1.7 times as run10. So the numbers below are not those of run10 itself; that needs its walls and pump in the loop.

Per D2 made or coming down, +- from the scatter between three repeats:
| | pumped | up gate 1 | up gate 2 | pumped [1e21/s] |
|---|---|---|---|---|
| **5.3e18** EIRENE alone | 0.3005 +- 0.0008 | 0.3528 +- 0.0005 | 0.3476 +- 0.0011 | 2.452 |
| loop, EIRENE's collisions | 0.3003 +- 0.0002 | 0.3515 +- 0.0002 | 0.3483 +- 0.0004 | 2.444 |
| difference | -0.1 +- 0.3 % | -0.4 +- 0.2 % | +0.2 +- 0.3 % | -0.3 +- 0.6 % |
| loop, real D2 | 0.2983 +- 0.0001 | 0.3514 | 0.3502 | 2.432 |
| real D2 against EIRENE's collisions | **-0.6 +- 0.1 %** | 0.0 | +0.6 | -0.5 +- 0.4 % |
| **3.9e19** EIRENE alone | 0.3070 +- 0.0005 | 0.3636 +- 0.0002 | 0.3294 +- 0.0006 | 2.556 |
| loop, EIRENE's collisions | 0.3083 +- 0.0001 | 0.3614 +- 0.0001 | 0.3303 +- 0.0002 | 2.573 |
| difference | +0.4 +- 0.2 % | -0.6 +- 0.1 % | +0.3 +- 0.2 % | +0.7 +- 0.3 % |
| loop, real D2 | 0.2941 +- 0.0002 | 0.3698 | 0.3361 | 2.489 |
| real D2 against EIRENE's collisions | **-4.6 +- 0.1 %** | +2.3 | +1.8 | -3.3 +- 0.1 % |

- The loop agrees with EIRENE alone within 0.7 % at both densities. **Against what collisions do, that is less good** (reviewer, first repeat, our model with and without collisions on the same input):
  | | without | with EIRENE's collisions | effect | loop minus EIRENE alone (3 repeats) |
  |---|---|---|---|---|
  | 5.3e18 pumped | 0.3005 | 0.3006 | +0.0001 | -0.0002 |
  | 5.3e18 up gate 1 | 0.3474 | 0.3519 | +0.0045 | -0.0013 |
  | 3.9e19 pumped | 0.2990 | 0.3081 | +0.0091 | +0.0012 |
  | 3.9e19 up gate 1 | 0.3514 | 0.3615 | +0.0101 | -0.0022 |
  At 5.3e18 the pumped fraction agrees as well without collisions: no test of the collision model. At 3.9e19 the difference is 13 % (pumped) and 22 % (gate 1) of the effect, if all of it comes from collisions; that is not known.
- **Errors in the table are standard errors.** With three repeats the 95 % limits are 4.3 times as wide. Beyond doubt: gate 1 at 3.9e19 (-0.6 +- 0.2 %), real D2 pumped (-0.6 +- 0.4 % and -4.6 +- 0.3 %). Not on their own: gate 1 at 5.3e18
  (-0.4 +- 0.5 %), pumped at 3.9e19 (+0.4 +- 0.5 %).
- Gate 1 is 0.4-0.6 % low at all three densities; from the hand-over at the gates, not from the collisions (2026-12-25-why-gate1-is-low.md).
- The -6.9 % for real D2 above belongs to 7e19, a density that no run has. No reference from EIRENE for these numbers: they are the effect of the collision model below the gates only; EIRENE keeps its own above them.
- Real D2 needed only groups a factor 4 apart (estimated error 0.06 % and 0.3-0.5 %).
- Collisions of D with D2 are in neither side (about half of the effect of collisions in run10).
