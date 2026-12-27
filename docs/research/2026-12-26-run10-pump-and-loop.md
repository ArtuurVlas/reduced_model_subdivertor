# run10: where the 2 % against 5 % comes from, and the coupled loop with the walls and pump of run10 (2026-12-26)
Local processes on 3 cores, no jobs, solps-iter only read. Marks: **[M]** measured in EIRENE's output, **[S]** read in the source or input, **[E]** estimated, **[A]** assumed.

## 1. The pump does take 5 %. Two things were left out of the count
**At the pump:** D atoms that hit it leave as D2. So "D2 arriving minus D2 leaving" is what is pumped minus what is made there. **Below the gates:** D also turns into D2 on surface 74, a half
transparent plate across the space (from 222.4, -264.3 to 244.9, -288.6 cm), which was missing from our list of walls. That is the 4 %.

Frozen copies of run10 (real_case_inputs.py), run10_balance.py. Pumped = EIRENE's own table "PUMPED FLUX", not 5 % x hits. 1e21 particles/s, +- from the iterations **[M]**:
| Pump alone (surface 103) | no neutral collisions | only D2-D2 | all collisions |
|---|---|---|---|
| D2 arriving | 69.07 | 82.31 | 90.38 |
| D2 made there from D: (D arriving - D leaving - D pumped) / 2 | 2.03 | 1.99 | 1.75 |
| D2 leaving | 67.65 | 80.18 | 87.61 |
| D2 pumped, from EIRENE's table | 3.45 | 4.12 | 4.52 |
| **pumped / arriving** | **5.000 %** | **5.000 %** | **5.000 %** |
| arriving - leaving, as counted before | 2.06 % | 2.58 % | 3.06 % |
| not accounted for | 0.00001 % | 0.00001 % | 0.00001 % |

D pumped: 5.07 / 4.99 / 4.99 (+- 0.05) % of the D that arrives.

| Space below the gates | no neutral collisions | only D2-D2 | all collisions |
|---|---|---|---|
| **D** down through the gates | 97.28 | 96.33 | 91.22 |
| D up | 5.61 | 5.66 | 7.34 |
| D turned into D2 at walls / plate 74 / pump | 80.68 / 6.68 / 4.07 | 79.13 / 7.33 / 3.98 | 73.58 / 6.60 / 3.50 |
| D pumped | 0.24 | 0.23 | 0.21 |
| not accounted for | < 1e-9 | < 1e-9 | < 1e-9 |
| **D2** down through the gates | 35.85 | 40.56 | 42.00 |
| D2 made at walls + plate 74 + pump | 45.71 | 45.22 | 41.84 |
| D2 up | 78.01 | 81.71 | 79.32 |
| D2 pumped | 3.45 | 4.12 | 4.52 |
| not accounted for, share of D2 in | +0.11 +- 0.06 % | -0.06 +- 0.05 % | -0.01 +- 0.04 % |
| the same without plate 74, as before | -4.0 % | -4.3 % | -3.9 % |

**All ten production runs** (run10_pump_production.py, original fort.44; the 5 % for D is put in from the input **[S]**, not read from a table): arriving - leaving runs from 1.2 to 2.5 %, but with the D2 made there added it is 4.98-5.00 % in every run.

What else was checked:
- **Input [S]:** RECYCT 0.95 for D and D2 on 103; RECYCF 0 for D2, 1 for D (only lets D reflect fast, 10 % does). EIRENE takes weight x (1 - RECYCT) out at every hit.
- **From behind** the pump plate is not seen (ILSIDE 3): no count, no pumping. The walls behind it recycle all, so nothing is lost there.
- **Units:** wldna, wldnm, wldra, wldrm count particles, a D2 as one. PUMPED FLUX is in ampere of particles; only its total counts a D2 twice.
- **No sink or source in the volume:** D closes to 1e-9, so no D2 is split below the gates. No other surface there pumps.
- The D2 balance scatters by about 0.02 % of the wall hits, with both signs and also without collisions (20 runs). Not traced; it averages out.

**So:** 0.05 x hits is the pumped D2, and all numbers with it stand. The earlier tests of the loop are not touched: plate 74 is fully transparent there and the D2 made at the pump was counted.
real_case_compare.py now counts plate 74. real_case_model.py is not usable: our geometry has no plate.

## 2. The coupled loop with 812 K walls and the pump of run10
EIRENE runs on this node (mindwell) with the existing executable. New switches of coupling_test_inputs.py: RUN10=1 (812 K walls, pump = surface 103 with 5 %), PLASMA=run10, BAFFLE (plate 74); series in run10_loop.sh.
All runs: only D2-D2 collisions, plate 74 away (our geometry has none), 1 m straight slice with the sources of the whole torus and the collision rate scaled back to the real density.
Shares per D2 made or coming down below the gates, +- standard error from 3 repeats **[M]**.

**A. Plasma of the earlier tests, density set to that of run10** (RATE 0.583: 3.9e19 /m3, 840 K; only 9 % of the D2 comes down through the gates, the rest is made below):
| | pumped | up gate 1 | up gate 2 |
|---|---|---|---|
| EIRENE alone | 0.0676 +- 0.0001 | 0.5455 +- 0.0003 | 0.3863 +- 0.0002 |
| loop, EIRENE's collisions | 0.0679 +- 0.0001 | 0.5446 +- 0.0004 | 0.3875 +- 0.0004 |
| difference | +0.5 +- 0.2 % | -0.2 +- 0.1 % | +0.3 +- 0.2 % |
| our solver without collisions, input of the loop | 0.0697 | 0.5308 | 0.3995 |
| EIRENE alone without D2-D2 collisions (3 repeats) | 0.0690 +- 0.0001 | 0.5255 +- 0.0004 | 0.4046 +- 0.0005 |

Here collisions lower the pumped share: -2.1 +- 0.2 % in EIRENE, -2.6 +- 0.2 % in our solver.

**B. Plasma of run10 itself** (RATE 1/14.18; the density follows and is not set: 3.3e19 /m3 at 920 K, copy of run10 3.5e19 at 917 K; 47 % of the D2 comes down through the gates, as in run10):
| | pumped | up gate 1 | up gate 2 | pumped [1e21/s] |
|---|---|---|---|---|
| EIRENE alone | 0.0506 +- 0.0002 | 0.5032 +- 0.0007 | 0.4462 +- 0.0008 | 3.91 |
| loop, EIRENE's collisions | 0.0497 +- 0.0001 | 0.4815 +- 0.0010 | 0.4688 +- 0.0010 | 3.88 |
| **difference** | **-1.9 +- 0.4 %** | **-4.3 +- 0.2 %** | **+5.1 +- 0.3 %** | -0.8 +- 0.4 % |
| loop, real D2 | 0.0462 +- 0.0001 | 0.4764 | 0.4774 | 3.65 |
| our solver without collisions, input of the loop | 0.0450 | 0.4659 | 0.4891 | 3.51 |
| EIRENE alone without D2-D2 collisions (2 independent iterations) | 0.0445 +- 0.0004 | 0.466 +- 0.003 | 0.490 +- 0.003 | 3.28 |

- **The 0.7 % of the earlier tests does not hold for run10.** The pumped share is 2 % low; 4-5 % of the flow through the gates goes to the wrong gate.
- Collisions raise the pumped share by 14 +- 1 % in EIRENE and by **15 % in our solver, each on its own input** (0.0433 to 0.0499). On a fixed input it is 10 % (the first version compared that with the 14 %, which was not fair:
  with collisions more D2 comes down, 0.47 against 0.44 of the source). With real D2 it is 3 %: pumped 7.0 % less than with EIRENE's collisions (per second 6.0 %).
- Error bars in B: the repeats are independent only from the second iteration on (see traps), so the larger of the two errors (repeats, pooled iterations) is given for EIRENE alone.

**Our solver on the input of EIRENE alone, without the loop** (run10_same_input.py), our solver minus EIRENE, % **[M]**:
| | pumped | up gate 1 | up gate 2 |
|---|---|---|---|
| no collisions in either | -2.4 | -4.3 | +4.1 |
| EIRENE's collisions in both | -1.4 | -3.4 | +3.9 |
| added by the loop | -0.5 | -1.0 | +1.1 |

The offset is there without collisions too, **so it does not come from the collision model.** EIRENE's noise in the first row is about 1 / 0.65 / 0.65 %.

**Cause: mostly the hand-over at the gates** (run10_first_hits.py). We let D2 enter evenly along a gate and straight down (cosine). EIRENE counted where it lands first **[M]**. That it skims across the gates is what we read from
these places; the direction itself was not measured here:
| D2 coming down, first hit in B | counted | assumed |
|---|---|---|
| dome (89-102) | 0.56 | 0.20 |
| inner wall | 0.27 | 0.47 |
| outer wall, pump | 0.16 | 0.33 |

| Our error, % (pumped / gate 1 / gate 2) | A | B |
|---|---|---|
| from the hand-over alone: view factors after the counted against the assumed first hit | +0.5 / -0.4 / +0.3 | -3.9 / -2.7 / +3.1 |
| the same with collisions after the first hit | +0.4 / -0.3 / +0.2 | -3.5 / -2.6 / +3.4 |
| loop against EIRENE alone | +0.5 / -0.2 / +0.3 | -1.9 / -4.3 / +5.1 |
| not explained | 0.0 / +0.2 / 0.0 | about +2 / -2 / +2, of which the loop itself -0.5 / -1.0 / +1.1 |

A is explained within its errors. In B, with the loop itself taken out, the hand-over explains the gates within about 1 %. In the pumped share about +2 % stays open, also without collisions: the hand-over (-3.5) and
something unknown (+2) partly cancel. The effect is that of
2026-12-25-why-gate1-is-low.md, but five times as much D2 comes down here.

**Checked and not the cause:** the two gaps beside the pump plate. Our geometry closed them; they are now openings and what enters comes out through the plate where view factors of the space behind it say
(run10_plate.py): pumped -0.3 % with collisions, 0.0 % without. Mesh 15 to 7.5 mm and 48 to 96 directions: below 0.05 %.

**What our model still leaves out**, EIRENE alone each time, plasma of run10, only D2-D2 collisions **[M]**:
| | pumped | up gate 1 | up gate 2 |
|---|---|---|---|
| straight slice, no plate (series B) | 0.0506 +- 0.0002 | 0.5032 +- 0.0007 | 0.4462 +- 0.0008 |
| straight slice with plate 74 (2 repeats) | 0.0505 +- 0.0003 | 0.5016 +- 0.0007 | 0.4476 +- 0.0009 |
| torus, no plate (1 run) | 0.0493 +- 0.0002 | 0.5348 +- 0.0014 | 0.4162 +- 0.0012 |
| torus with plate 74 (1 run) | 0.0487 +- 0.0001 | 0.5302 +- 0.0018 | 0.4209 +- 0.0020 |
| copy of the real run10 | 0.0480 +- 0.0005 | 0.5374 +- 0.0023 | 0.4152 +- 0.0025 |

- **Plate 74 changes the shares little:** 0.3 % at most in the slice, about 1 % in the torus (1-3 standard errors, one run each). It matters for the balance, because D becomes D2 there.
- **The torus shape matters as much as the hand-over:** pumped -3 to -4 %, gate 1 +6 %, gate 2 -6 to -7 % against a straight slice. Our solver is straight, so it misses this. With it the test setup comes within 2.5 standard errors
  of the copy of run10.

**Like run10:** plasma, puff, walls at 812 K with 10 % reflection, pump with 5 %, density and temperature of the gas, share of D2 through the gates.
**Not like run10:** straight slice instead of torus; plate 74 away; only D2-D2 collisions (D with D2 and D with D are off in both codes); plasma frozen, so the pumping does not act back on it.

**Trap:** REPEAT (ERMIN 0.3 % higher) does nothing for the plasma of run10, because its fixed 10 % reflection does not use ERMIN: two runs without collisions were the same to 4 digits. With collisions the runs
drift apart after the first iteration (scatter between runs = scatter between iterations), so those repeats count.
The run without D2-D2 collisions was made longer (15 iterations), but without collisions nearly all iterations use the same random numbers: still two independent values, 0.0436 and 0.0446 pumped.

**Open:** the +2 % in the pumped share in B; the hand-over itself (being built on branch av/gate-inflow, 2026-12-27-gate-inflow.md); the torus shape in our solver.

## 3. run10 with the masses on the two D-D2 cards swapped (EIRENE only)
SOLPS writes "R-H-H2 EL 2 1" and "R-H2-H EL 1 2". EIRENE then takes the rate at T for D on D2 and at T/4 for D2 on D **[S]**, so D hits D2 up to 4^0.25 = 1.41 times as often as D2 hits D. With the masses swapped both are at T/2.
**T/2 is the right value, not only the symmetric one (reviewer).** The reaction data are for hydrogen; twice the mass at T moves like hydrogen at T/2. The cards for D-D and D2-D2 already give T/2. As written, D on D2 is 19 % too high and
D2 on D 16 % too low. Cause: xstel.f divides the card mass by the mass of the virtual species, which is that of the particle that flies, not of its partner.
Copies of real10_all in scratch coupling_test/cards, only these masses changed (run10_cards.py; what counts is MASSP in eirene_physics_model.input.json, the card texts are only copied). Same particles and iterations.
**Rates, read from fort.13 [M]:** as written, median ratio 1.4142; swapped, 1.0000 in 98 of 100 cells (lowest cell 0.987, reviewer).

Six runs of each, first 4 of 13 iterations left out, +- from the scatter between the runs **[M]**; energy **[E]**: from EIRENE's rates and means per cell, not from an energy tally:
| | as written | swapped | change |
|---|---|---|---|
| D2 hits on the pump [1e21/s] | 90.4 +- 0.5 | 94.1 +- 0.7 | +4.2 +- 1.0 % |
| D2 pumped [1e21/s] | 4.52 +- 0.03 | 4.71 +- 0.04 | +4.2 +- 1.0 % |
| pumped share | 0.0537 +- 0.0003 | 0.0554 +- 0.0004 | +3.3 +- 1.0 % |
| up gate 1 / gate 2 | 0.522 / 0.424 | 0.522 / 0.423 | 0.0 +- 0.4 / -0.4 +- 0.6 % |
| D2 density below the gates [1e19 /m3] | 3.54 +- 0.02 | 3.61 +- 0.02 | +1.9 +- 0.9 % |
| whole run: D loses / D2 gets [kW] | 125.6 / 89.2 (29 % gone) | 106.0 / 106.0 | -16 / +19 % (+- 0.2) |
| below the gates: D loses / D2 gets [kW] | 8.04 / 5.69 (29 % gone) | 6.96 / 6.96 | -13 / +22 % (+- 1.2) |

- **The cards matter by 4 % for the pumping of run10**, and the energy that disappears is gone with the swapped ones. One iteration scatters by about 3 % in the pumped share, so one short run does not show it.
- **Error bars are honest (reviewer, own evaluation: pumped +4.1 +- 1.0 %):** after the first iteration the runs scatter as independent ones do, although the plasma strata have fixed seeds. One more swapped run with all seeds of
  real10_all as they were gives a pumped share of 0.0563 +- 0.0004.
- Part of the +4 % is that about 0.6 +- 0.4 % more nuclei come down: the cards also act above the gates.
- **Not tested:** what it does to the plasma (frozen here) and other runs.

*Corrected on 2026-12-27 after the review (findings_run10.md): the first version said T/2 only makes the rates equal, "every cell", and warned that the error bars could be too small.*
