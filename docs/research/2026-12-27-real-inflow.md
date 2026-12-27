# Measured inflow in the standard model (2026-12-27)
The standard model (`collisions="real"`: ES-BGK plus temperature groups) now takes the gas that comes through the gates molecule by molecule (`arriving=`), as the other two choices already did. Reviewed on 2026-12-27: the inflow code is right; the limits the reviewer found are at the end.

## Result
- **It works.** Flux, momentum and energy are kept to rounding (1e-11). Without `arriving` every result is bit-identical to model-v1 (52 arrays of 9 cases) and tests/test_version1.py passes.
- **Against particle simulation** with slanted hot beams next to cold gas: pumped gas 0.3 / 0.5 / 1.1 % off at Kn 3 / 1 / 0.3. That holds for these beams; faster, narrow ones in dense gas are worse (Limits). The same gas let in evenly and straight down, as before: about 10 % off.
- **Plasma of run10:** measured instead of even inflow changes the pumped gas by +2.8 %, gate 1 by +3.2 %, gate 2 by -3.6 %, about the same as with EIRENE's collision rate (+2.8 / +3.6 / -4.1 %).
- **The same molecules in a particle simulation** (f): pumped gas -1.2 %, gates within 0.1 %, density -1.4 %; at three times the density -1.1 %, 0.1 % and -2.0 %. The energy that goes up gate 2 is 2 to 4 % too low.
- **Cost:** in that case 166 s instead of 128 s on one core. With EIRENE's collisions it is 5 s: the groups cost the time, not the measured inflow.

## The rule: which molecule goes to which group
The groups are divided by temperature, but one molecule has only an energy. At 1000 K it can be hot gas or the tail of cold gas. The present model puts a cold Maxwellian in group 0 with its tail.

**Chosen:** see the inflow of a gate as a sum of Maxwellians at rest, one per group, each with a temperature within the limits of its group. Take the sum that most likely gives these molecules
(maximum likelihood, found with expectation maximisation, Dempster, Laird & Rubin 1977). A molecule then belongs to each group with the chance that it comes from that group's Maxwellian, as a part between 0 and 1 (`groups.divide`).
- **Why this one:** the collisions between groups are computed as if every group is close to a Maxwellian. This rule makes the groups as close to that as the molecules allow. No number was tuned.
- The Maxwellians only decide who goes where. Place, velocity and strength of a molecule stay as measured, so everything is kept exactly.
- Molecules drawn from one Maxwellian per group go back to their groups. With a finite sample some spread to the neighbour group; that does not change the answers (table below).
- A molecule too fast for the speeds of its group goes to the next group; the speeds of the last group reach the fastest molecule.

**Alternatives** ("released" gas gives no example: it is all in group 0. The gradual division of collision products needs the temperatures of two groups, which a single molecule does not have):
| Rule | Keeps everything | Becomes the present model | Objection |
|---|---|---|---|
| whole molecule by its energy, m v^2 / 3 k or E / 2 k | yes | no | 36-49 % of the flux of the test mix goes to a hot group, 18 % is hot |
| chance from the Maxwellians in `gates` | yes | exactly | relies on the user giving Maxwellians that fit the molecules |
| **most likely Maxwellians (chosen)** | yes | yes, for many molecules | a search per gate, 0.2-0.7 s |

**Does it matter?** Mixed cold and hot gas, box and JT-60SA shape, mean of 4 samples; difference with the Maxwellian inflow in %:
| | pumped, gates | mean temperature | energy up gate 1 |
|---|---|---|---|
| chosen, against the rule with the given Maxwellians, all Kn | < 0.02 | < 0.01 | < 0.01 |
| by energy, Kn 1 | 0.1-0.2 | -0.4 to -0.5 | +0.4 to +0.6 |
| by energy, Kn 0.3 | up to 0.2 | -0.7 to -1.0 | +0.9 to +1.4 |

So it matters little for the pumped gas and up to about 1 % for temperature and energy, more in denser gas.

**Number of groups:** from the Maxwellians in `gates` and from the molecules (`groups.hottest`: their mean energy, and the fastest one, at a chance of 1 in 1000 for cold gas to give it). So hot molecules are seen also when `gates` says cold.
The trials on the rough mesh, the start from an earlier result, the balance per group and the flows up work as before. `solve_within` chooses anew when the strength or energy of the molecules changes by a factor 1.5.

## Tests
**(a) Kept exactly:** test with 4000 molecules, one of them very fast, summed over all groups: 1e-11.

**(b) Molecules drawn from the Maxwellians** (2 x 50 000 per gate, 4 samples, Kn 3, 1, 0.3): difference with the Maxwellian inflow, one sample scatters by about the number in brackets.
| in % | pumped | gate 1 | gate 2 | density | temperature |
|---|---|---|---|---|---|
| box | +0.10 to +0.15 (0.12) | -0.14 to -0.17 (0.18) | -0.02 to +0.05 (0.08) | -0.23 to +0.08 (0.05) | -0.06 to +0.07 (0.08) |
| JT-60SA | -0.09 to -0.12 (0.16) | +0.05 to +0.07 (0.13) | 0 to -0.03 (0.12) | -0.25 to -0.09 (0.08) | +0.02 to +0.09 (0.07) |

- The same random numbers were used at every Kn, so the three are not independent.
- **The density at Kn 3 is 0.2 % too low, and that is not noise:** single molecules on only 8 speeds per direction. With 16 speeds 0.08 %, with 28 it is 0.03 %. The pumped gas moves by 0.04 %. Left as it is; `S=16` removes most of it (since the review `model.solve` passes S on to the standard model; before, it ignored it).

**(c) Only cold gas:** one group; equal to dvm.solve with ES-BGK and `arriving` to 1e-9.

**(d) Particle simulation** (audit_dsmc.c, real pair collisions with the cross section of collisions/gas.py; the cold group has the viscosity of that cross section here). JT-60SA shape, Kn = free path of the 300 K gas over 0.5 m (in (b): over 4 area / circumference, so the same Kn is another density). Through the first third of gate 1 a beam of 400 K and 4500 m/s,
50 degrees from straight in; through the first third of gate 2 gas of 1500 K with 2500 m/s at 65 degrees; 30 and 20 % of the molecules of the gate; the rest 300 K. Difference with the simulation in %: pumped / gate 1 / gate 2 / mean density.
| | Kn 3 | Kn 1 | Kn 0.3 |
|---|---|---|---|
| **standard, molecule by molecule** | +0.3 / 0.0 / -0.2 / +0.1 | +0.5 / -0.2 / -0.2 / +0.3 | +1.1 / -0.9 / -0.1 / +0.1 |
| the same, groups a factor 1.41 apart | +0.3 / 0.0 / -0.2 / +0.1 | +0.5 / -0.2 / -0.3 / +0.3 | +0.5 / -0.1 / -0.4 / -0.3 |
| whole molecules by energy (E / 2 k) | +0.1 / -0.1 / -0.2 / 0.0 | +0.4 / -0.5 / -0.2 / +0.1 | +1.8 / -1.8 / +0.4 / +0.5 |
| one gas (ES-BGK), molecule by molecule | +0.9 / -0.3 / -0.4 / +0.7 | +2.2 / -0.9 / -0.6 / +1.4 | +4.5 / -2.3 / -1.0 / +2.4 |
| standard, even along the gate, direction kept | -4.6 / +2.1 / +0.9 / -4.1 | -4.2 / +1.9 / +0.8 / -3.9 | -2.7 / +0.9 / +0.9 / -3.3 |
| standard, even and straight down | -10.6 / +9.9 / -3.7 / -9.9 | -10.5 / +10.5 / -4.3 / -9.6 | -10.7 / +12.2 / -5.5 / -9.1 |

- Statistical error of the simulation 0.01-0.06 % (4 runs). Half the time step: no change. Smaller cells (20 instead of 30 mm, Kn 0.3): 0.15-0.2 %.
- First row: mean temperature within 0.5 %, energy up the gates within 0.4 %. The measured viscosity instead of that of the cross section changes less than 0.1 %.
- At Kn 3 and 1 the rule by energy is as good as the chosen one in this case (pumped even 0.1 % nearer); only Kn 0.3 separates them.

**(e) Plasma of run10, frozen** (B_open of the gate-inflow study, 99 000 molecules, walls 812 K). EIRENE is no reference here: it uses other collision rates.
| pumped / gate 1 / gate 2 | even | measured | change |
|---|---|---|---|
| standard, groups chosen by itself (7) | 0.0463 / 0.4818 / 0.4719 | 0.0476 / 0.4973 / 0.4550 | +2.8 / +3.2 / -3.6 % |
| standard, ratio 2 (12 groups) | 0.0465 / 0.4831 / 0.4704 | 0.0477 / 0.4976 / 0.4547 | +2.6 / +3.0 / -3.3 % |
| EIRENE's collision rate (earlier study) | 0.0498 / 0.4860 / 0.4642 | 0.0512 / 0.5034 / 0.4454 | +2.8 / +3.6 / -4.1 % |

- Density +5 %, energy per molecule that goes up +5 % (gate 1) and +10 % (gate 2). Halving the sample moves the shares by at most 0.2 %.
- Other rules here, with 7 groups: given Maxwellians -0.2 / -0.3 / +0.4 %, by energy +0.6 / +0.1 / -0.2 % against the chosen one: within the estimated error of the groups (0.5-1 %).
  With 12 groups the given Maxwellians and the chosen rule give the same four printed digits or one apart (0.2 % for the pumped gas can be seen, not less).
- One warning in the rough trials that choose the groups (3 % of the collisions of one group where its density came out negative), none for the results.

**(f) The inflow of run10 against particle simulation.** Every molecule that EIRENE sends down (99 000), walls at 812 K, plate that pumps 5 %, D2 set free at the walls (53 % of all). Left out in both: the gaps beside the plate and what is set free behind it.
So this tests the collisions, not run10 itself. Same cross section in both. Mean free path 0.15 m at the density of run10. Difference with the simulation in %:
| | pumped | gate 1 | gate 2 | density | temperature | energy up gate 1 | gate 2 |
|---|---|---|---|---|---|---|---|
| **run10: standard (7 groups)** | -1.2 | +0.1 | +0.1 | -1.4 | +0.8 | -0.5 | -2.1 |
| groups a factor 1.41 apart (22) | -1.1 | +0.2 | -0.1 | -1.2 | +0.4 | -0.2 | -2.2 |
| one gas, no groups | +4.1 | +1.1 | -1.6 | +2.9 | +0.7 | -0.3 | 0.0 |
| BGK with EIRENE's rate | +6.1 | +1.4 | -2.2 | +3.4 | +1.5 | +4.5 | +5.2 |
| standard, even inflow | -4.1 | -3.1 | +3.8 | -6.4 | +0.2 | -8.3 | -7.8 |
| **3 x denser: standard (7 groups)** | -1.1 | 0.0 | +0.1 | -2.0 | +1.7 | -1.2 | -3.6 |
| groups a factor 1.41 apart (22) | -1.1 | +0.2 | -0.1 | -1.4 | +0.6 | -1.0 | -4.0 |
| one gas, no groups | +7.8 | +2.2 | -3.4 | +6.2 | +0.5 | +0.4 | -2.1 |
| BGK with EIRENE's rate | +11.3 | +2.5 | -4.1 | +7.4 | +1.8 | +9.0 | +7.1 |
| standard, even inflow | -1.9 | -2.9 | +3.5 | -4.4 | +1.4 | -14.2 | -17.9 |

- Statistical error of the simulation: 0.03 % for the pumped gas (0.13 % at 3 x), at most 0.04 % for the rest (3 runs). Half the time step: pumped +0.2 %, the rest at most 0.04 % (one run each). Half the cells, half the time step and 2.5 x the molecules together: the same (reviewer).
- The -1.2 % does not shrink with narrower groups or more speeds (`S=28`): it is the collision model, not its resolution. The estimated error (0.5 and 1.1 %) covers the groups only.
- **Without any collisions** the pumped gas is only 2.3 % too low here (reviewer; solver and simulation without collisions agree: 0.0471 / 0.4832 / 0.4696). So for the pumped share alone the standard model catches about half of the effect of the collisions; for gates, density and energy it is clearly better.
- **It depends on the cross section of D2** (reviewer; pumped, % from the simulation with that gas; EIRENE's BGK / standard model as delivered): table of gas.py +6.1 / -1.4; scaled to the measured viscosity up to 2200 K +5.6 / -1.8; viscosity of rate_d2 at every temperature +5.1 / -2.2;
  table x 2 above 1 eV +4.5 / -2.8; x 0.5 +7.0 / -0.5. The energy going up is not robust: draw no conclusion on energy from this table. Not tested: scattering that favours small angles, another published cross section above 1 eV, rotation.
- The hot gas of run10 comes in from many directions (mean direction 0.54-0.79 per range of speed; 0.67 is a cosine, near 1 a beam), so the bad cases under Limits do not apply to it.
- Script run10_inflow_dsmc.py; output claude_keep/run10_dsmc.

**(g) Closed loop with EIRENE, plasma of run10, frozen** (gate_loop.sh with COLLISIONS=real; EIRENE with its own collisions above the gates, the standard model below; 3 rounds from the settled loop with EIRENE's collisions).
| | pumped / gate 1 / gate 2 | pumped [1/s] |
|---|---|---|
| EIRENE's collisions below the gates, rounds 2-5 | 0.0513 / 0.5061 / 0.4426 | 3.96e21 |
| standard model, round 1 | 0.0477 / 0.4999 / 0.4524 | 3.67e21 |
| round 2 | 0.0479 / 0.5000 / 0.4521 | 3.72e21 |
| round 3 | 0.0476 / 0.4958 / 0.4566 | 3.69e21 |
| EIRENE alone | 0.0506 / 0.5032 / 0.4462 | |

- The loop is stable. The pumped share is 6.9 % lower than with EIRENE's collisions in the same loop, the pumped flow 6.4 % (rounds 2-3; scatter between rounds about 1 %). The gates still moved by 1 % in round 3, so they are not settled, and the two rounds are not independent.
- This fits (f), where both models have the same input: BGK with EIRENE's rate +6.1 %, the standard model -1.2 % from the simulation, 7 % apart. Where the 7.3 points come from (reviewer): the collision rate 0.1, BGK instead of ES-BGK 1.9, one temperature for hot and cold molecules instead of groups 5.3. An earlier version of this note blamed the rate for part of it: wrong. Real pair collisions in a gas with EIRENE's own rate pump the same as our D2, so a better D2-D2 rate in EIRENE would not repair it: it is the form of the model.
- So with D2-D2 collisions and the plasma of run10, EIRENE's collisions pump too much D2, by 4.5 to 7 % depending on the cross section of D2. In the loop the standard model pumps about 4 to 7 % less (5.6 % less than EIRENE alone). One plasma, which does not respond.

## Limits
- **Fast, narrow beams in dense gas** (found by the reviewer with an independent particle simulation in a box; also in model-v1, so due to the groups, not to this inflow). A beam with 20 % of the flux of gate 1, 20 degrees from straight in,
  gives pumped / gate 1 / gate 2 in % of the simulation:
  | beam | Kn 1 | Kn 0.3 | Kn 0.1 |
  |---|---|---|---|
  | 9000 m/s, 300 K, and a second one through gate 2 | +0.4 / -0.3 / -0.3 | -2.3 / +0.9 / +2.0 (S=28; no solution with the default) | -5.8 / +4.3 / +3.8 (S=28) |
  | 6000 m/s, 1500 K | | | -3.8 / +6.6 / -0.8 |
  | 4500 m/s, 400 K | | | +0.5 / -1.3 / +0.4 |

  Narrower groups do not cure it (-10 % for the first at Kn 0.1). Probable cause, not tested: collision products are sorted by temperature only, so a beam that is itself cold puts fast products in the cold group.
  With groups chosen by itself the model warned in the two cases tried at Kn 0.1 (estimated error 4.8 and 4.2 %); with a fixed `ratio` it says nothing.
- **Speeds:** with the default 8 speeds of group 0 a cold beam (300 K) of 6000 m/s or more loses up to 0.3 % of its molecules without a word; above that there is an error message. Use `S=28` then.
- **Hot gas that `hottest` misses** (gates says cold) costs at most 0.26 % of the pumped gas when 1-5 % of the flux is hot, 0.7 % when 20 % is (at 910 K). Kn 1 and 0.3.
- The Maxwellians of the rule are at rest and one per gate and group. A beam, or gas that changes along the gate, is divided less sharply than possible; nothing is lost by that. Case (d) has both.
- When the molecules are cold to the eye of `hottest` and `gates` says cold too, there are no groups, also if a trace of hot gas is there.
- `mesh_size` as a function of place made the choice of groups fail (also in model-v1); repaired.

Scripts in reference_checks: real_inflow.py (b, rules), real_inflow_dsmc.py (d), gate_inflow.py with `real` (e; GATE_MESH=.003 TOL=1e-4). Output: scratch, claude_keep/real_inflow. Tests: tests/test_arriving.py, 27 s.
