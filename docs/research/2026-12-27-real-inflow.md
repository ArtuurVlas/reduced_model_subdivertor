# Measured inflow in the standard model (2026-12-27)
The standard model (`collisions="real"`: ES-BGK plus temperature groups) now takes the gas that comes through the gates molecule by molecule (`arriving=`), as the other two choices already did. Not reviewed yet.

## Result
- **It works.** Flux, momentum and energy are kept to rounding (1e-11). Without `arriving` every result is bit-identical to model-v1 (52 arrays of 9 cases) and tests/test_version1.py passes.
- **Against particle simulation** with slanted hot beams next to cold gas: pumped gas 0.3 / 0.5 / 1.1 % off at Kn 3 / 1 / 0.3. The same gas let in evenly and straight down, as before: about 10 % off.
- **Plasma of run10:** measured instead of even inflow changes the pumped gas by +2.8 %, gate 1 by +3.2 %, gate 2 by -3.6 %, about the same as with EIRENE's collision rate (+2.8 / +3.6 / -4.1 %).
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
- **The density at Kn 3 is 0.2 % too low, and that is not noise:** single molecules on only 8 speeds per direction. With 16 speeds 0.08 %, with 28 it is 0.03 %. The pumped gas moves by 0.04 %. Left as it is; `S=16` removes most of it.

**(c) Only cold gas:** one group; equal to dvm.solve with ES-BGK and `arriving` to 1e-9.

**(d) Particle simulation** (audit_dsmc.c, real pair collisions with the cross section of collisions/gas.py; the cold group has the viscosity of that cross section here). JT-60SA shape. Through the first third of gate 1 a beam of 400 K and 4500 m/s,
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
  With 12 groups the given Maxwellians and the chosen rule agree within 0.02 %.
- One warning in the rough trials that choose the groups (3 % of the collisions of one group where its density came out negative), none for the results.

## Limits
- The Maxwellians of the rule are at rest and one per gate and group. A beam, or gas that changes along the gate, is divided less sharply than possible; nothing is lost by that. Case (d) has both.
- (d) is one set of beams in one shape, no hot walls. No closed loop with EIRENE was run with the standard model.
- When the molecules are cold to the eye of `hottest` and `gates` says cold too, there are no groups, also if a trace of hot gas is there.
- `mesh_size` as a function of place made the choice of groups fail (also in model-v1); repaired.

Scripts in reference_checks: real_inflow.py (b, rules), real_inflow_dsmc.py (d), gate_inflow.py with `real` (e; GATE_MESH=.003 TOL=1e-4). Output: scratch, claude_keep/real_inflow. Tests: tests/test_arriving.py, 27 s.
