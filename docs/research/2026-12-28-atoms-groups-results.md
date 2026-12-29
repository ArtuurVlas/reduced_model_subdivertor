# D atoms with temperature groups: results (2026-12-28, corrected after two reviews)
Branch `av/atoms-groups`, code `collisions/atomgroups.py` and `products.c`, design in `2026-12-28-atoms-groups-design.md`. Used with `atoms.solve(..., ratio=2.0)`. **It is an option; the default is unchanged, to the last bit.** Nothing fitted. Local runs, no jobs.
The first version of this note (01b8232) had wrong statements about new2 and softened two others: see "After the review", which lists what is withdrawn.

## Answer
**With groups the errors of density and temperature drop by a factor 5 to 9 on average, those of the pumped share by 2. The exception is gas close to a fluid (new case rev5): there the D density stays 7 to 9 % too low.** Against our own particle simulation with the same cross sections and walls, 22 cases with collisions (all but `mine1_only_dd2`, as in the first version):
| Error, mean size (largest) | no groups, 01b8232 | no groups, now | groups, 01b8232 | **groups, now** |
|---|---|---|---|---|
| pumped nuclei | 1.2 % (4.6 %) | 1.2 % (4.6 %) | 0.6 % (2.5 %) | **0.6 %** (1.8 %) |
| D that reaches the pump as D | 2.4 % (6.7 %) | 2.2 % (6.7 %) | 1.1 % (7.4 %) | **0.7 %** (3.0 %) |
| D density | 6.5 % (25.8 %) | 6.0 % (25.8 %) | 2.1 % (11.2 %) | **1.1 %** (8.5 %) |
| D2 density | 6.8 % (12.8 %) | 6.6 % (12.8 %) | 1.0 % (3.2 %) | **0.9 %** (2.1 %) |
| temperature of D | 8.0 % (30.2 %) | 8.0 % (30.2 %) | 1.6 % (7.2 %) | **1.1 %** (5.3 %) |
| temperature of D2 | 7.4 % (16.6 %) | 7.6 % (16.6 %) | 1.3 % (5.1 %) | **0.9 %** (2.1 %) |

- **Which code gave which number.** 01b8232 is the version that was reviewed first: products sorted by temperature, no repair of beams. "Now": products sorted by energy, beams of D repaired. Only rev1 has a beam of D, so only there the repair counts.
  One exception: 01b8232 cannot solve rev5 with groups at all; that number is its sorting in the present code, with the slower way of solving.
- The change of the sorting was decided on physics; the cases chosen before it was made (rev2 to rev5) confirm it for density and temperature. For the pumped share it makes no difference on average.
- **What the sorting alone does:** old sorting with the repair, 22 cases: pumped 0.6, D pumped as D 0.8, D density 1.6, D2 density 0.9, T of D 1.6, T of D2 1.1 %. The rest of the gain is the repair, in rev1.
- **Per set** (no groups now / groups 01b8232 / groups now): the 17 cases of the first version: pumped 1.3 / 0.6 / 0.6, D density 4.3 / 1.1 / 0.8, D2 density 7.0 / 0.9 / 0.9, T of D 6.5 / 1.1 / 0.8, T of D2 7.8 / 1.0 / 0.8 %. The 5 new ones: 0.8 / 0.4 / 0.4, 11.7 / 5.5 / 2.3, 5.4 / 1.2 / 0.8, 13.2 / 3.4 / 2.1, 6.9 / 2.1 / 1.0 %.
- **What does not get better with groups:** the pumped share where it was already good, because errors cancelled there. JT-60SA dense goes from -0.7 to -1.1 %, box without reflection from +0.5 to -0.7 %, D pumped as D at 1000 K from -0.5 to -1.3 %.
- **Cost: 1 to 8 times the present model for gas at the gates**, about 19 times for inflow atom by atom; typically 2 (10-50 s on one core). Dense gas is slow: rev5 13 minutes on 25 mm against 5.5, new2 35 minutes on its fine mesh against 7. The present model ran with a tighter tolerance (1e-5 against 1e-4). Some runs shared their core with others, so times are rough.

## After the review
The review (another agent, 2026-12-28) said "yes, after fixes". I checked its points one by one and agree with all six, with two changes to the first.

**1. Which group a product of a collision goes to: changed.** Inflow and reflected atoms were sorted by energy with the flow in it, products by temperature alone. A group is a label for a stream between two collisions, so a free flight may not change it. Behind a gate the mean energy of a stream stays the same,
its temperature drops (only half of the directions is there). So products must be sorted by energy too. **Now: mean energy seen from the flow of the coldest D2 group at that place.**
- **Not as seen from the walls**, which is what the review tried: then gas that is in equilibrium but flows would leave the coldest group, and the answer would depend on the observer. Seen from the local flow neither happens; both are tests now.
- The energy of a product is worked out exactly; the formula of the review misses a term when the masses differ. The numbers hardly differ from those of the review.
- **Units still differ:** products in the local temperature of the coldest D2 group, inflow and reflected atoms in the temperature of the coldest wall, because the local one is not known beforehand. Local units for the reflected atoms change nothing above 0.1 % (mine1, mine3, rev2).
- Number, momentum and energy of each pair of groups stay exact (1e-15); only the group a product is counted in changes.
- **Order of work:** design change committed 21:28, five new cases committed 21:29, first of them run after that, code changed 21:31.

**The five new cases**, in % of the particle simulation: without groups / groups, sorted by temperature / **groups, sorted by energy (now)**. **All three with the present code, so with the repair of beams**, to show the sorting alone. For rev1 the row below it has the numbers before the repair.
| Case | pumped | D pumped | n D | n D2 | T D | T D2 |
|---|---|---|---|---|---|---|
| rev1 (beam of D, 15 000 m/s, JT-60SA shape) | +0.5 / +0.8 / **+0.7** | +1.0 / -0.8 / **-0.8** | -1.8 / +0.7 / **+0.8** | -3.4 / +0.7 / **+0.6** | +2.4 / -1.2 / **-1.2** | +4.0 / -1.6 / **-1.6** |
| rev1 before the repair (first two: as 01b8232) | +0.4 / +0.6 / +0.5 | -5.9 / -7.4 / -7.4 | -13.6 / -11.2 / -11.2 | -5.9 / -2.4 / -2.4 | +1.0 / -2.5 / -2.4 | -0.1 / -5.1 / -5.0 |
| rev2 (two D gases, 35 000 and 3500 K, step) | +1.5 / -0.5 / **-0.7** | +2.7 / +0.5 / **+0.3** | -14.9 / -2.5 / **-1.0** | -11.7 / -2.1 / **-1.7** | +19.6 / +2.8 / **+1.1** | +15.9 / +2.1 / **+1.1** |
| rev3 (more D than D2, plates) | +0.2 / -0.5 / **-0.5** | +1.9 / +0.3 / **+0.4** | -3.8 / -0.9 / **-0.4** | -6.7 / -0.8 / **-0.8** | +2.4 / +0.8 / **+0.4** | +7.9 / +1.3 / **+0.8** |
| rev4 (D2 faster than sound) | -0.3 / +0.3 / **+0.3** | -6.7 / +2.2 / **+2.6** | -25.8 / -2.1 / **-0.7** | -2.3 / -0.7 / **-0.7** | +30.2 / +3.7 / **+2.6** | +3.6 / +0.8 / **+0.6** |
| rev5 (densest, 1.7e20 /m3; 25 mm) | -1.6 / -0.2 / **+0.0** | +1.0 / -3.8 / **-3.0** | -12.1 / -10.8 / **-8.5** | -3.0 / -0.1 / **+0.3** | +11.3 / +7.2 / **+5.3** | +2.9 / +1.2 / **+0.7** |

- **Sorting by energy is better in density and temperature wherever it matters** (rev2 to rev5) and changes the pumped share by at most 0.3 %. rev1 does not care. In rev4 D pumped as D gets slightly worse (+2.2 -> +2.6 %).
- **rev4 without groups shows how far the present model can be off:** D density -26 %, T of D +30 %.
- rev5 was compared on 25 mm triangles, in averages only; the simulation has 6.25 mm.

**Two faults that a new case (rev1) brought to light, both with a beam of D and not with the sorting:**
- **13 % of a beam of D was lost** (15 000 m/s, 2000 K): four angles out of the plane are too few for a narrow beam. The number of angles now follows from the beam (8 here; 4 as before without a beam). The model without groups had the same fault.
- **0.1 % of the nuclei was lost** in the D2 that such a beam knocks on: the speed grid of those groups was too coarse. Now 0.003 %.
- So rev1 is a clean test of the sorting, but not of the treatment of beams: that was repaired after seeing it.

**2. new2 is not near a fluid.** The first version said "free path 5 mm". It is **44 mm for D2 and 118 mm for D** in a room of 0.5 m: Knudsen number about 0.1. It is the densest of the old cases, not more. The fine mesh was not needed either (25 mm gives the same within 0.2 %).
**So nothing tested the range near a fluid. rev5 was meant to, with a Knudsen number of 0.01 to 0.02. It came out at 0.034 for D2 (free path 17 mm, 5 mm at the gates) and 0.065 for D (32 mm):** I had estimated it from the density at the gates. Denser than anything before, but the range below 0.03 is still untested.
- **Result there:** the pumped share is good (0.0 % on 25 mm, -0.4 % on 12.5 mm; without groups -1.6 and -1.7 %). **The D density is not: -8.5 % on 25 mm, -7.0 % on 12.5 mm** (without groups -12 % on both), T of D +5 % (without +11 %).
  A factor 1.41 brings -6.9 and +3.5 % on 25 mm, so part is the width of the groups and part the mesh. The rest is not explained; thermal diffusion (point 5) may be some of it.
- The simulation is not the reason: with a time step 4 times shorter the D density changes by 1 %, the rest by 0.6 % at most. That shorter step is the reference used here; the case was committed with the longer one, which was too long for D. **The change helps the model:** against the first reference the D density was 1 point further off (-9.5 instead of -8.5 % on 25 mm, -8.0 instead of -7.0 % on 12.5 mm).
- **The solver had to be extended for it.** With mixing of rounds rev5 did not settle with 1, 4 or 12 sweeps per round. With 30 sweeps per round and no mixing it goes down steadily. `atoms.solve` now tries the first and goes over to the second by itself, with a message; any other error stops it; where both settle they give the same answer (new2 on 50 mm: pumped share equal to 5e-5).

- **A warning now comes with every answer below a Knudsen number of 0.05 for D2.** Free path of D2 from the collision rates, median over the area; length = square root of the area of the gas. It changes no number. The value is in the result as `knudsen` (rev5 0.033 on 50 mm, new2 0.089, dense 0.18, JT-60SA dense 0.17).
- **At twice the density of rev5 the solver stops with an error** (second review: both ways on 50 mm, the slower one on 25 mm). So factor 2 ends just beyond rev5. No wrong answer without an error was found.

**3. Part of the error is already in the D2 groups, without any D** (measured by the review, D2 alone against the same particle simulation; not repeated by me):
| Case, D2 only | factor 2: pumped, n, T | factor 1.41 |
|---|---|---|
| 4e19 at 300 K at both gates, 1e19 at 5000 K at one | -1.35 -1.85 +1.97 | -0.90 -0.95 +0.98 |
| 2e19 at 900 K and 5e18 at 30 000 K at one gate, 5e18 at 300 K at the other | -1.46 -2.46 +2.27 | -1.09 -1.43 +0.96 |

Same signs as with D: too few pumped, too little gas, too hot. What is left with D in dense gas is of this size.

**4. Two of my own reasons to drop it were met by the version that was reviewed.** new2 was -2.51 % (limit 2.5 %) and did not settle at a factor 1.19. I also raised the limit on rounds after new2 failed at 1.41. The first version called this "on the line" and "mixed"; that was too soft. **Now:** new2 is at -1.8 %. At 1.41 it settles and nearly all errors go (-1.1 -0.2 -1.4 -0.1 +1.1 +0.5). **At 1.19 it still fails**, with an error (1.5 % of the nuclei missing), so that reason still holds for new2.

**5. Thermal diffusion is missing** (D drifting to the hot side because of the temperature alone). The review puts the factor at -0.03 to -0.08; over a factor 3 in temperature that is at most about 9 % in the ratio of D to D2. The model has zero, with and without groups. The particle simulation has it, so it is part of the errors in dense gas.

**6. McCormack's correction of stress and heat flux is used for D with D and D with D2 between groups, not for D2 with D2.** In the review's test with one gas split in two that is worth at most 0.4 %.

**Same sorting for D2 with D2: not done, a proposal.** The physical reason for energy holds there just as well. It was left out because the test cases do not improve and to keep model-v3 as it is: a choice on test cases, not on physics. The D2 groups (model-v3) still sort products by temperature alone, so D2 is sorted by two rules, depending on what hit it. A try as an option:
- D2 alone settles and moves to the answer of narrower groups (hot case: pumped 0.1855 -> 0.1870, factor 1.41 gives 0.1871).
- **With D it brings no clear gain at a factor 2:** mine1 and dense get slightly worse (T of D2 +1.4 -> +1.5 and +1.3 -> +1.9 %), new2 slightly better in the pumped share (-1.8 -> -1.6 %).
- **Why new2 did not settle with it:** not the rule. There is a solution, reached in 66 rounds when the rule is switched on gradually and in 93 with fewer sweeps per round, both with the same pumped share. The mixing of rounds overshoots: the total amount of D2 and the share of its coldest groups swing together.

## All cases
In % of the particle simulation: without groups / groups, products sorted by temperature / **groups as they are now**. **All with the present code**; the second column equals 01b8232 except for rev1 (beam repaired since, see above) and rev5 (needs the slower way). "rms": over the triangles. "noise": statistical error of the pumped share.

| case | pumped | D pumped | n D | n D2 | T D | T D2 | rms n D | rms n D2 | noise pumped | time [s] |
|---|---|---|---|---|---|---|---|---|---|---|
| box:none | -0.2 / -0.2 / -0.2 | -0.1 / -0.1 / -0.1 | +0.1 / +0.1 / +0.1 | +0.2 / +0.2 / +0.2 | +0.1 / +0.1 / +0.1 | -0.1 / -0.1 / -0.1 | 0.9 / 0.9 / 0.9 | 0.3 / 0.3 / 0.3 | 0.05 | 4 / 4 / 4 |
| box:none_fixed | -0.0 / -0.0 / -0.0 | -0.3 / -0.3 / -0.3 | +0.3 / +0.3 / +0.3 | +0.3 / +0.3 / +0.3 | -0.2 / -0.2 / -0.2 | -0.1 / -0.1 / -0.1 | 1.7 / 1.7 / 1.7 | 0.5 / 0.5 / 0.5 | 0.08 | 0 / 0 / 0 |
| box:thin | -0.2 / -0.2 / -0.2 | +0.2 / -0.2 / -0.2 | -0.1 / +0.5 / +0.5 | -1.7 / -0.0 / -0.1 | +0.6 / -0.2 / -0.2 | +2.3 / -0.3 / -0.2 | 0.7 / 0.9 / 0.9 | 1.8 / 0.3 / 0.3 | 0.06 | 9 / 18 / 18 |
| box:medium | -0.6 / -0.6 / -0.7 | +1.9 / -0.2 / -0.1 | -2.0 / +1.0 / +1.0 | -7.9 / -0.7 / -0.9 | +4.1 / -0.4 / -0.3 | +7.7 / -0.2 / -0.1 | 2.3 / 1.3 / 1.2 | 8.2 / 0.8 / 1.0 | 0.07 | 12 / 25 / 25 |
| box:hot | -0.8 / -0.2 / -0.2 | +2.2 / +0.4 / +0.4 | +0.1 / +0.2 / +0.2 | -11.5 / +0.3 / +0.3 | +2.1 / +0.3 / +0.3 | +10.6 / -1.8 / -1.7 | 0.6 / 0.5 / 0.4 | 11.8 / 0.5 / 0.5 | 0.06 | 11 / 24 / 23 |
| box:dense | -2.5 / -1.1 / -1.3 | +4.0 / +0.6 / +0.7 | -5.9 / +0.3 / +0.3 | -9.5 / -1.5 / -1.7 | +10.0 / +1.1 / +1.2 | +8.8 / +1.1 / +1.3 | 6.2 / 0.6 / 0.6 | 9.8 / 1.8 / 2.0 | 0.03 | 25 / 45 / 45 |
| box:cool | -0.1 / -0.1 / -0.1 | -0.5 / -1.5 / -1.3 | -1.3 / -1.0 / -0.5 | -0.6 / -0.5 / -0.5 | +1.6 / +1.0 / +0.5 | +0.5 / +0.4 / +0.3 | 1.8 / 1.6 / 1.2 | 0.7 / 0.6 / 0.6 | 0.05 | 8 / 10 / 9 |
| box:sticky | +0.5 / -0.7 / -0.7 | +1.0 / +0.3 / +0.4 | -6.3 / -0.9 / -0.5 | -5.0 / -1.2 / -1.2 | +5.5 / +0.8 / +0.5 | +6.4 / +0.9 / +0.7 | 6.9 / 1.6 / 1.4 | 5.4 / 1.3 / 1.3 | 0.08 | 6 / 14 / 15 |
| box:medium_no_d2d2 | -1.0 / -0.5 / -0.6 | +0.6 / -0.4 / -0.3 | -2.8 / +1.1 / +1.1 | -2.6 / -0.1 / -0.2 | +3.6 / -0.6 / -0.5 | +3.8 / -0.9 / -0.8 | 3.0 / 1.3 / 1.3 | 2.7 / 0.3 / 0.4 | 0.08 | 10 / 16 / 20 |
| box:mine1 | -1.4 / -1.1 / -1.1 | +2.6 / +1.5 / +1.2 | -15.5 / -2.5 / -1.4 | -12.8 / -2.2 / -1.8 | +21.8 / +3.2 / +1.9 | +16.6 / +2.5 / +1.4 | 16.7 / 2.7 / 1.6 | 13.3 / 2.4 / 1.9 | 0.16 | 8 / 32 / 31 |
| box:mine1_only_dd2 | -4.4 / -0.2 / -0.4 | +2.4 / +0.8 / +0.7 | -21.0 / -1.7 / -0.9 | -8.1 / -0.6 / -0.6 | +30.5 / +2.3 / +1.3 | +15.1 / +1.1 / +0.3 | 22.5 / 1.9 / 1.1 | 8.3 / 0.7 / 0.7 | 0.13 | 4 / 15 / 15 |
| box:mine2 | -2.4 / +0.1 / +0.1 | +3.7 / +0.8 / +0.8 | -1.4 / +0.1 / +0.0 | -12.7 / +0.3 / +0.3 | +4.6 / +0.6 / +0.6 | +13.7 / -0.8 / -0.8 | 1.9 / 0.8 / 0.7 | 13.3 / 0.6 / 0.6 | 0.03 | 13 / 29 / 32 |
| box:mine3 | -2.0 / -0.4 / -0.4 | +3.5 / -0.3 / -0.4 | -0.4 / -1.0 / -0.9 | -8.6 / -1.3 / -1.3 | +4.5 / +1.3 / +1.1 | +6.4 / +2.1 / +2.0 | 1.1 / 1.2 / 1.0 | 8.9 / 1.5 / 1.4 | 0.07 | 15 / 21 / 20 |
| step:medium | -0.3 / -0.3 / -0.4 | +0.9 / +0.1 / +0.1 | -1.0 / +0.7 / +0.7 | -6.2 / -0.7 / -0.8 | +2.1 / -0.5 / -0.4 | +6.3 / -0.3 / -0.2 | 1.1 / 0.8 / 0.8 | 6.5 / 0.8 / 0.9 | 0.03 | 6 / 12 / 12 |
| jt60sa_subdivertor:thin | -0.1 / -0.1 / -0.1 | +0.2 / -0.0 / -0.0 | -0.1 / +0.2 / +0.2 | -0.6 / -0.1 / -0.1 | +0.2 / -0.0 / -0.0 | +0.8 / -0.2 / -0.2 | 0.9 / 0.9 / 0.9 | 0.7 / 0.2 / 0.2 | 0.04 | 9 / 17 / 17 |
| jt60sa_subdivertor:medium | -0.3 / -0.3 / -0.4 | +1.0 / +0.0 / +0.1 | -0.8 / +0.7 / +0.7 | -3.9 / -0.5 / -0.6 | +1.6 / -0.2 / -0.2 | +4.5 / -0.2 / -0.2 | 1.2 / 1.0 / 1.0 | 4.2 / 0.6 / 0.7 | 0.03 | 14 / 22 / 22 |
| jt60sa_subdivertor:dense | -0.7 / -1.0 / -1.1 | +3.2 / +0.7 / +0.8 | -5.8 / +1.0 / +1.1 | -7.7 / -1.4 / -1.6 | +8.7 / +0.5 / +0.5 | +8.4 / +0.5 / +0.6 | 6.6 / 1.2 / 1.4 | 8.4 / 1.5 / 1.6 | 0.04 | 23 / 33 / 32 |
| box_mixed:new1 | -1.4 / -0.5 / -0.6 | +5.1 / +0.5 / +0.6 | -12.8 / +0.1 / +0.0 | -11.5 / -0.3 / -0.5 | +18.6 / +0.8 / +1.0 | +15.8 / -0.1 / +0.1 | 14.3 / 0.8 / 0.8 | 12.2 / 0.8 / 0.9 | 0.04 | 32 / 51 / 51 |
| box:new2 | -4.6 / -2.5 / -1.8 | +4.6 / +1.7 / +1.0 | -13.2 / -6.3 / -3.4 | -8.4 / -3.2 / -2.1 | +18.1 / +6.7 / +3.4 | +8.2 / +3.7 / +2.1 | 14.8 / 6.8 / 3.8 | 8.8 / 3.5 / 2.3 | 0.05 | 402 / 923 / 2093 |
| step:new3 | +2.7 / -0.5 / -0.5 | +0.5 / -0.7 / -0.6 | -3.5 / -0.3 / +0.1 | -7.7 / -1.3 / -1.4 | +2.7 / +0.9 / +0.6 | +12.1 / +1.3 / +1.4 | 4.8 / 1.1 / 0.9 | 9.3 / 1.3 / 1.5 | 0.03 | 6 / 12 / 11 |
| jt60sa_subdivertor:rev1 | +0.5 / +0.8 / +0.7 | +1.0 / -0.8 / -0.8 | -1.8 / +0.7 / +0.8 | -3.4 / +0.7 / +0.6 | +2.4 / -1.2 / -1.2 | +4.0 / -1.6 / -1.6 | 3.1 / 1.7 / 1.7 | 4.8 / 1.0 / 1.0 | 0.03 | 89 / 129 / 100 |
| step:rev2 | +1.5 / -0.5 / -0.7 | +2.7 / +0.5 / +0.3 | -14.9 / -2.5 / -1.0 | -11.7 / -2.1 / -1.7 | +19.6 / +2.8 / +1.1 | +15.9 / +2.1 / +1.1 | 16.4 / 2.7 / 1.2 | 12.2 / 2.3 / 1.9 | 0.09 | 4 / 12 / 15 |
| box_mixed:rev3 | +0.2 / -0.5 / -0.5 | +1.9 / +0.3 / +0.4 | -3.8 / -0.9 / -0.4 | -6.7 / -0.8 / -0.8 | +2.4 / +0.8 / +0.4 | +7.9 / +1.3 / +0.8 | 5.4 / 2.5 / 2.2 | 7.7 / 1.3 / 1.2 | 0.02 | 8 / 24 / 27 |
| box:rev4 | -0.3 / +0.3 / +0.3 | -6.7 / +2.2 / +2.6 | -25.8 / -2.1 / -0.7 | -2.3 / -0.7 / -0.7 | +30.2 / +3.7 / +2.6 | +3.6 / +0.8 / +0.6 | 28.1 / 2.5 / 1.4 | 3.6 / 1.1 / 1.1 | 0.03 | 20 / 96 / 151 |
| box:rev5 | -1.6 / -0.2 / +0.0 | +1.0 / -3.8 / -3.0 | -12.1 / -10.8 / -8.5 | -3.0 / -0.1 / +0.3 | +11.3 / +7.2 / +5.3 | +2.9 / +1.2 / +0.7 | - | - | 0.02 | 331 / 1446 / 773 |

- `none`, `none_fixed`: no collisions. `medium_no_d2d2`, `mine1_only_dd2`: only some of the collisions, in both.
- **new1, new2, new3 were written down and committed before any of them was run**, with the first version of the code: hot D2 and D at two gates with half transparent plates; dense gas; hot D2 (20 000 K) that heats colder D. **rev1 to rev5** likewise, before the change of the sorting.
  new2 and mine1 are no test of the new sorting: the fault was found on them.

## Measured inflow, D and D2 together
`atoms.solve(arriving=..., arriving_atoms=...)`: every particle with its own place, velocity and strength; model and simulation get the same list. Without groups -> with groups (now). The new sorting changes at most 0.4 % here.
| Case (mesh) | pumped | gate1 | gate2 | D pumped | n D | n D2 | T D | T D2 |
|---|---|---|---|---|---|---|---|---|
| beams (20 mm) | +0.4 -> -0.2 | -0.1 -> +0.1 | -0.2 -> -0.1 | +0.4 -> -0.5 | +0.0 -> +0.6 | -2.8 -> -0.2 | +2.1 -> +0.3 | +4.4 -> -0.3 |
| run10 (10 mm) | +3.9 -> -1.1 | +0.7 -> +0.3 | -1.2 -> -0.2 | -2.2 -> +0.4 | -6.7 -> +1.3 | +0.9 -> -1.0 | +10.5 -> -0.7 | +4.3 -> +0.4 |
| run10w (10 mm) | +2.8 -> -0.5 | +0.4 -> +0.2 | -0.7 -> -0.2 | +7.3 -> +0.8 | +3.7 -> +0.4 | -3.1 -> -0.7 | +1.0 -> +0.4 | +7.2 -> -0.3 |

- **Angles (second review):** each atom is put on two angles out of the plane. With 4 angles the stream comes in 3 to 4 % too dense, although flux, momentum and energy are exact. With groups there are now as many as bring that below 0.3 % (24 here).
  **Without groups there are still 4**, to keep the default as it is; there it is worth about 0.5 % in the D density of beams (second review). Before this change the numbers with groups were, for D density and T of D: beams +1.2 and +0.4, run10 +2.4 and +1.0, run10w +0.9 and +0.6 %.
  From 12 to 24 angles the averages move by at most 0.2 %, from 24 to 32 by less than 0.05 % (20 mm).
- **The price of 24 angles:** run10 6 minutes (before 1.4, without groups 0.3), run10w 12 minutes, on a shared core. That is about 19 times the model without groups. Part of it for run10: 18 rounds instead of 9. `P=12` by hand took half to two thirds of the time of 24 angles on 20 mm, and is within 0.2 %.
- **beams:** slanted beams of D (6 eV) and D2 next to cold gas. **run10:** the 183 000 D and 99 000 D2 that EIRENE sends down through the gates in run10, with its reflection (0.1, 0.1) and walls (812 K). **run10w:** the same gas with tungsten walls (TRIM).
- **This is not a comparison with run10 itself:** plate 74 and the gaps beside the pump are left out in both.
- **D and D2 one by one matter much more than the collision model** (first version): with one Maxwellian per gate of the same flux, momentum and energy, also with groups, D pumped as D is +39 % (run10) and +64 % (beams), and the D density -9 and +26 %.
- **run10 needs a finer mesh than the other cases** (first version): pumped share +0.5, -1.1, -1.4 % with triangles of 20, 10 and 7 mm. It has nearly settled at 7 mm.
- What stays: D that goes back up through gate 2 in run10 is 3.5 % too many (5.4 % without groups). That is 2 % of the nuclei.
- Statistical error of the simulation: 0.1 % in the pumped share (two runs for beams and run10, one for run10w).

## Checks
| Check | Result |
|---|---|
| Default path (D2 groups, arriving D2, `dvm.solve`, two cases with D) against the version before this work | **the same to the last bit**, checked again after the last change. Exception on purpose: D that comes in as a beam now gets enough angles, also without groups |
| Products of a collision against 4 million pairs drawn at random, skewed and slanted | equal within the noise |
| Products summed over the groups = present model (`atoms.Pair`), with and without flow | 1e-14 |
| Equal masses = `groups.exchange` | 5e-16 when sorted by temperature as there, and when sorted by energy if all groups flow together. Otherwise they now differ on purpose |
| Energy of a product: between those of its two partners' extremes, straight line, same for a moving observer; gas in equilibrium stays in the coldest group; a stream keeps its group | tests |
| **Published: Ne-Ar plates** (Ho et al. 2016), with the products of the groups, sorted and added up again | shear stress within 2.7 %, heat flux within 2.4 %, as the present model. No independent test: the coefficients come from the same paper. First version; the sums do not depend on the sorting |
| Nuclei in = out | within 1e-4 with a factor 2 (new2 on a coarse mesh of 50 mm: 1.5e-4; slower way on 50 mm: 2.1e-4); 3e-4 at worst with narrower groups (new2 at 1.41) |
| Balance of every single group | checked in every run, but **looser with D:** groups that carry less than 0.1 x tol of the flow are not checked (D2 alone: 0.01 x tol). With tol 1e-4 that is a hundred-thousandth of what flows through all groups |
| Energy and momentum that D loses = D2 gets | 1e-15 (energy); tested for both |
| No collisions | the present solver |
| One gas split in two halves behaves as the whole | done by the review: within 0.25 % in two gases, 0.4 % in a dense one |
| A trace of D | D2 as without D |
| Directions x 2, angles x 2, mesh / 1.5 (mine1, JT-60SA dense, mine3, rev2) | at most 0.06 % |
| Tests | complete normal set: 581 passed, 1 skipped (needs an EIRENE run that is not there), 11 slow ones not run; 30 of them in `tests/test_atomgroups.py` |

**Narrower groups** (change against a factor 2, in %):
| Case | factor | pumped | D pumped | n D | n D2 | T D | T D2 |
|---|---|---|---|---|---|---|---|
| mine1 | 1.41 | +0.16 | -0.43 | +1.51 | +1.20 | -1.78 | -1.48 |
| mine1 | 1.19 | +0.31 | -0.51 | +1.90 | +1.64 | -2.22 | -1.83 |
| JT-60SA dense | 1.41 | +0.42 | -0.40 | +1.03 | +1.13 | -1.19 | -1.25 |
| JT-60SA dense | 1.19 | +0.83 | -0.80 | +1.27 | +1.76 | -1.79 | -1.74 |
| mine3 | 1.41 | +0.52 | -1.39 | -0.04 | +2.23 | -1.09 | -1.56 |
| mine3 | 1.19 | +0.50 | -1.70 | -0.06 | +2.56 | -1.20 | -1.76 |
| rev2 | 1.41 | +0.03 | -0.11 | +1.13 | +1.01 | -1.18 | -1.09 |
| rev2 | 1.19 | +0.10 | -0.17 | +1.46 | +1.36 | -1.54 | -1.40 |

**A factor 2 leaves 1 to 2 % in densities and temperatures; 1.41 takes most of that away.** mine1, rev2 and new2 then agree with the simulation within about 1 % (new2 1.4 %). Not everything improves: in JT-60SA dense the D density goes from +1.1 to +2.1 % (1.19: +2.4 %), in mine3 D pumped as D from -0.4 to -1.8 %.
Near a fluid (rev5) 1.41 works on 25 mm (38 minutes) and fails on 50 mm, where no start is found.

**Against the reasons to drop it** (design, section 5):
| Reason | Reviewed version | Now |
|---|---|---|
| Conservation or a limit fails | no | no |
| Pumped nuclei worse than 2.5 % in any case, or worse on average | **met: new2 -2.51 %.** Average better | no: -1.8 % (new2). Average better: 1.2 -> 0.6 % |
| D2 density in hot, mine1, mine2 and D density in mine1 not halved | halved and more | halved and more: 11.5 -> 0.3, 12.8 -> 1.8, 12.7 -> 0.3, 15.5 -> 1.4 % |
| Narrower groups do not settle, or move away | **met: new2 does not settle at 1.19** | **still met by new2 at 1.19**; at 1.41 it settles. The four cases of the table settle down to 1.19. Most numbers move towards the simulation, not all |
| More than 10 times the cost | no | no for gas at the gates (8 times at most, rev4); **yes for inflow atom by atom, about 19 times**, since it has 24 angles |

## Correction to the earlier note
**The temperature of D2 in the reference of `2026-12-26-atoms-results.md` was up to 6 % too low.** The simulation sampled before the collisions of a time step, and the step was set for 300 K gas. Now it samples half before and half after, with a step 4 times shorter.
Pumped share and densities hardly change (at most 0.5 and 0.7 %), T of D by up to -2.9 %. All numbers here, also "without groups", use the new reference. The largest error in T of D2, box:hot, still has about 0.3 % of time step in it.

## What is published and what is ours
- **Published:** products of a collision for any two masses (Bobylev & Gamba 2006); number of collisions from the exchange of momentum and energy (Bobylev et al. 2018); stress and heat flux (McCormack 1973); mixing of rounds (Anderson; Walker & Ni 2011).
- **Ours:** putting them together for groups of two gases; adding McCormack's difference evenly over s; the two formulas for stress and heat of a product; which group a reflected D goes to; **sorting products by their energy seen from the coldest D2 group**. I found no paper that does this combination.

## Not proven, and limits
- **No theorem** that entropy only grows or that the distribution stays positive.
- One rate for all speeds within a pair of groups; a D2 or D that was hit is known by a few moments only. No thermal diffusion. Products of D2 with D2 still sorted by temperature alone.
- **Near a fluid:** see rev5: D density 7 to 9 % too low, slow, and narrower groups may not start. Below a Knudsen number of 0.03 nothing was tested. Narrow groups in dense gas also give trouble with D2 alone: a similar case settles in 29 rounds with a factor 1.41 and fails with 1.19.
- Fast narrow beams of D in dense gas are tested in one case only (rev1, thin to medium gas).
- **The choice of the factor is not automatic here** as `groups.solve_within` does for D2 alone; the user picks 2.0 or less.
- No `start`: a loop with EIRENE cannot yet continue from the last answer. Only `collisions="real"`, not EIRENE's rates.
- Not compared with run10 with plate 74 in this step. The changes after the first review were reviewed (second review: fit as default after fixes); the corrections after the second were not.
- **The particle simulation is ours too**, with the same cross sections, even scattering and walls. An error in those does not show here.

## Repeat
From the root, with env.sh: `atoms_groups_steps.py <case> 0.25 1 <folder>` (simulation), `atoms_groups_cases.py <folder> <now|2t|2> all|new|review`, `atoms_groups_table.py <folder>`, `atoms_groups_measured.py`, `atoms_groups_converged.py`, `atoms_plates.py products`, all in `docs/research/reference_checks/`.
Output: `/scratch/leuven/380/vsc38070/claude_keep/atoms_groups/` (`reviewed/`, `after_measured/`, `ref/`).

