# D atoms with temperature groups: results (2026-12-28)
Branch `av/atoms-groups`, code `collisions/atomgroups.py` and `products.c`, design in `2026-12-28-atoms-groups-design.md`. Used with `atoms.solve(..., ratio=2.0)`. **It is an option; the default is unchanged, to the last bit.** Nothing fitted. Local runs, no jobs.

## Answer
**The errors of density and temperature drop by a factor 4 to 8 on average, those of the pumped share by 2. The weak spot that is left is dense gas (new2).** Against our own particle simulation with the same cross sections and walls, over 17 cases with collisions (the 14 of the earlier note, 3 chosen after the code was finished):
| Error, mean size (largest) | without groups | with groups |
|---|---|---|
| pumped nuclei | 1.3 % (4.6 %) | **0.6 %** (2.5 %) |
| D that reaches the pump as D | 2.1 % (5.1 %) | **0.6 %** (1.7 %) |
| D density | 4.3 % (15.5 %) | **1.1 %** (6.3 %) |
| D2 density | 7.0 % (12.8 %) | **0.9 %** (3.2 %) |
| temperature of D | 6.5 % (21.8 %) | **1.1 %** (6.7 %) |
| temperature of D2 | 7.8 % (16.6 %) | **1.0 %** (3.7 %) |

**The worst cases:**
| Case | pumped nuclei | D density | D2 density | T of D | T of D2 |
|---|---|---|---|---|---|
| mine1 (fast and slow D) | -1.4 -> -1.1 | -15.5 -> -2.5 | -12.8 -> -2.2 | +21.8 -> +3.2 | +16.6 -> +2.5 |
| mine2 (D 5 eV) | -2.4 -> +0.1 | -1.4 -> +0.1 | -12.7 -> +0.3 | +4.6 -> +0.6 | +13.7 -> -0.8 |
| mine3 (many D) | -2.0 -> -0.4 | -0.4 -> -1.0 | -8.6 -> -1.3 | +4.5 -> +1.3 | +6.4 -> +2.1 |
| hot (D 5 eV) | -0.8 -> -0.2 | +0.1 -> +0.2 | -11.5 -> +0.3 | +2.1 -> +0.3 | +10.6 -> -1.8 |
| dense | -2.5 -> -1.1 | -5.9 -> +0.3 | -9.5 -> -1.5 | +10.0 -> +1.1 | +8.8 -> +1.1 |
| JT-60SA dense | -0.7 -> -1.0 | -5.8 -> +1.0 | -7.7 -> -1.4 | +8.7 -> +0.5 | +8.4 -> +0.5 |
| new1 | -1.4 -> -0.5 | -12.8 -> +0.1 | -11.5 -> -0.3 | +18.6 -> +0.8 | +15.8 -> -0.1 |
| **new2 (near a fluid)** | -4.6 -> -2.5 | -13.2 -> -6.3 | -8.4 -> -3.2 | +18.1 -> +6.7 | +8.2 -> +3.7 |
| new3 | +2.7 -> -0.5 | -3.5 -> -0.3 | -7.7 -> -1.3 | +2.7 -> +0.9 | +12.1 -> +1.3 |

- **new2, near a fluid, is only half repaired:** pumped share -2.5 %, D density -6 %, D temperature +7 %. It is not the reference (cells twice as large or a time step twice as long change that by 0.5 % at most) and not the mesh or tolerance of the solver (0.2 %).
  Narrower groups (factor 1.41) bring it to -1.9 / -4.5 / +4.8 %, so part of it is the width of the groups. The rest is not explained.
- **What does not get better:** the pumped share where it was already good. JT-60SA dense goes from -0.7 to -1.0 %, box without reflection from +0.5 to -0.7 %, D pumped as D at 1000 K from -0.5 to -1.5 %. Without groups, errors partly cancelled there.
- **Cost: 1.3 to 4 times the present model** (typically 2; 10-50 s on one core, 15 minutes for new2 with 7000 triangles). With the measured inflow of run10: 5 times (19 s -> 98 s). The present model ran with a tighter tolerance (1e-5 against 1e-4).
- **Limit of what this shows:** the particle simulation is ours too, with the same cross sections, even scattering and walls. An error in those does not show here.

## All cases
In % of the particle simulation, without groups -> with groups. "rms": over the triangles. The statistical error of the pumped share is in the column "noise".

| case | pumped | D pumped | n D | n D2 | T D | T D2 | rms n D | rms n D2 | noise pumped | time [s] |
|---|---|---|---|---|---|---|---|---|---|---|
| box:none | -0.2 -> -0.2 | -0.1 -> -0.1 | +0.1 -> +0.1 | +0.2 -> +0.2 | +0.1 -> +0.1 | -0.1 -> -0.1 | 0.9 -> 0.9 | 0.3 -> 0.3 | 0.05 | 4 -> 4 |
| box:none_fixed | -0.0 -> -0.0 | -0.3 -> -0.3 | +0.3 -> +0.3 | +0.3 -> +0.3 | -0.2 -> -0.2 | -0.1 -> -0.1 | 1.7 -> 1.7 | 0.5 -> 0.5 | 0.08 | 0 -> 0 |
| box:thin | -0.2 -> -0.2 | +0.2 -> -0.2 | -0.1 -> +0.5 | -1.7 -> -0.0 | +0.6 -> -0.2 | +2.3 -> -0.3 | 0.7 -> 0.9 | 1.8 -> 0.3 | 0.06 | 9 -> 18 |
| box:medium | -0.6 -> -0.6 | +1.9 -> -0.2 | -2.0 -> +1.0 | -7.9 -> -0.7 | +4.1 -> -0.4 | +7.7 -> -0.2 | 2.3 -> 1.3 | 8.2 -> 0.8 | 0.07 | 12 -> 25 |
| box:hot | -0.8 -> -0.2 | +2.2 -> +0.4 | +0.1 -> +0.2 | -11.5 -> +0.3 | +2.1 -> +0.3 | +10.6 -> -1.8 | 0.6 -> 0.5 | 11.8 -> 0.5 | 0.06 | 11 -> 24 |
| box:dense | -2.5 -> -1.1 | +4.0 -> +0.6 | -5.9 -> +0.3 | -9.5 -> -1.5 | +10.0 -> +1.1 | +8.8 -> +1.1 | 6.2 -> 0.6 | 9.8 -> 1.8 | 0.03 | 25 -> 45 |
| box:cool | -0.1 -> -0.1 | -0.5 -> -1.5 | -1.3 -> -1.0 | -0.6 -> -0.5 | +1.6 -> +1.0 | +0.5 -> +0.4 | 1.8 -> 1.6 | 0.7 -> 0.6 | 0.05 | 8 -> 10 |
| box:sticky | +0.5 -> -0.7 | +1.0 -> +0.3 | -6.3 -> -0.9 | -5.0 -> -1.2 | +5.5 -> +0.8 | +6.4 -> +0.9 | 6.9 -> 1.6 | 5.4 -> 1.3 | 0.08 | 6 -> 14 |
| box:medium_no_d2d2 | -1.0 -> -0.5 | +0.6 -> -0.4 | -2.8 -> +1.1 | -2.6 -> -0.1 | +3.6 -> -0.6 | +3.8 -> -0.9 | 3.0 -> 1.3 | 2.7 -> 0.3 | 0.08 | 10 -> 16 |
| box:mine1 | -1.4 -> -1.1 | +2.6 -> +1.5 | -15.5 -> -2.5 | -12.8 -> -2.2 | +21.8 -> +3.2 | +16.6 -> +2.5 | 16.7 -> 2.7 | 13.3 -> 2.4 | 0.16 | 8 -> 32 |
| box:mine1_only_dd2 | -4.4 -> -0.2 | +2.4 -> +0.8 | -21.0 -> -1.7 | -8.1 -> -0.6 | +30.5 -> +2.3 | +15.1 -> +1.1 | 22.5 -> 1.9 | 8.3 -> 0.7 | 0.13 | 4 -> 15 |
| box:mine2 | -2.4 -> +0.1 | +3.7 -> +0.8 | -1.4 -> +0.1 | -12.7 -> +0.3 | +4.6 -> +0.6 | +13.7 -> -0.8 | 1.9 -> 0.8 | 13.3 -> 0.6 | 0.03 | 13 -> 29 |
| box:mine3 | -2.0 -> -0.4 | +3.5 -> -0.3 | -0.4 -> -1.0 | -8.6 -> -1.3 | +4.5 -> +1.3 | +6.4 -> +2.1 | 1.1 -> 1.2 | 8.9 -> 1.5 | 0.07 | 15 -> 21 |
| step:medium | -0.3 -> -0.3 | +0.9 -> +0.1 | -1.0 -> +0.7 | -6.2 -> -0.7 | +2.1 -> -0.5 | +6.3 -> -0.3 | 1.1 -> 0.8 | 6.5 -> 0.8 | 0.03 | 6 -> 12 |
| jt60sa_subdivertor:thin | -0.1 -> -0.1 | +0.2 -> -0.0 | -0.1 -> +0.2 | -0.6 -> -0.1 | +0.2 -> -0.0 | +0.8 -> -0.2 | 0.9 -> 0.9 | 0.7 -> 0.2 | 0.04 | 9 -> 17 |
| jt60sa_subdivertor:medium | -0.3 -> -0.3 | +1.0 -> +0.0 | -0.8 -> +0.7 | -3.9 -> -0.5 | +1.6 -> -0.2 | +4.5 -> -0.2 | 1.2 -> 1.0 | 4.2 -> 0.6 | 0.03 | 14 -> 22 |
| jt60sa_subdivertor:dense | -0.7 -> -1.0 | +3.2 -> +0.7 | -5.8 -> +1.0 | -7.7 -> -1.4 | +8.7 -> +0.5 | +8.4 -> +0.5 | 6.6 -> 1.2 | 8.4 -> 1.5 | 0.04 | 23 -> 33 |
| box_mixed:new1 | -1.4 -> -0.5 | +5.1 -> +0.5 | -12.8 -> +0.1 | -11.5 -> -0.3 | +18.6 -> +0.8 | +15.8 -> -0.1 | 14.3 -> 0.8 | 12.2 -> 0.8 | 0.04 | 32 -> 51 |
| box:new2 | -4.6 -> -2.5 | +4.6 -> +1.7 | -13.2 -> -6.3 | -8.4 -> -3.2 | +18.1 -> +6.7 | +8.2 -> +3.7 | 14.8 -> 6.8 | 8.8 -> 3.5 | 0.05 | 402 -> 923 |
| step:new3 | +2.7 -> -0.5 | +0.5 -> -0.7 | -3.5 -> -0.3 | -7.7 -> -1.3 | +2.7 -> +0.9 | +12.1 -> +1.3 | 4.8 -> 1.1 | 9.3 -> 1.3 | 0.03 | 6 -> 10 |

- `none`, `none_fixed`: no collisions. `medium_no_d2d2`, `mine1_only_dd2`: only some of the collisions, in both.
- **new1, new2, new3 were written down and committed before any of them was run**: hot D2 and D at two gates with half transparent plates; near a fluid (free path 5 mm in a room of 0.5 m); hot D2 (20 000 K) that heats colder D.
  The mesh and duration of new2 were changed before its first run, because the triangles were larger than the free path.

## Measured inflow, D and D2 together
`atoms.solve(arriving=..., arriving_atoms=...)`: every particle with its own place, velocity and strength; model and simulation get the same list.
| Case (mesh) | pumped | gate1 | gate2 | D pumped | n D | n D2 | T D | T D2 |
|---|---|---|---|---|---|---|---|---|
| beams (20 mm) | +0.4 -> -0.2 | -0.1 -> +0.1 | -0.2 -> -0.1 | +0.4 -> -0.7 | +0.0 -> +1.2 | -2.8 -> -0.3 | +2.1 -> +0.4 | +4.4 -> -0.2 |
| run10 (10 mm) | +3.9 -> -1.1 | +0.7 -> +0.3 | -1.2 -> -0.2 | -2.2 -> +0.2 | -6.7 -> +2.0 | +0.9 -> -1.1 | +10.5 -> +1.4 | +4.3 -> +0.6 |
| run10w (10 mm) | +2.8 -> -0.6 | +0.4 -> +0.2 | -0.7 -> -0.2 | +7.3 -> +0.6 | +3.7 -> +0.9 | -3.1 -> -0.7 | +1.0 -> +0.6 | +7.2 -> -0.2 |

- **beams:** slanted beams of D (6 eV) and D2 next to cold gas. **run10:** the 183 000 D and 99 000 D2 that EIRENE sends down through the gates in run10, with its reflection (0.1, 0.1) and walls (812 K). **run10w:** the same gas with tungsten walls (TRIM).
- **This is not a comparison with run10 itself:** plate 74 and the gaps beside the pump are left out in both.
- **D and D2 one by one matter much more than the collision model:** with one Maxwellian per gate of the same flux, momentum and energy, also with groups, D pumped as D is +39 % (run10) and +64 % (beams), and the D density -9 and +26 %.
- **run10 needs a finer mesh than the other cases:** pumped share +0.5, -1.1, -1.4 % with triangles of 20, 10 and 7 mm. It has nearly settled at 7 mm.
- What stays: D that goes back up through gate 2 in run10 is 4.5 % too many (5.4 % without groups). That is 2 % of the nuclei.
- Statistical error of the simulation: 0.1 % in the pumped share (two runs for beams and run10, one for run10w).

## Checks
| Check | Result |
|---|---|
| Default path (D2 groups, arriving D2, `dvm.solve`, two cases with D) against the version before this work | **the same to the last bit** |
| Products of a collision against 4 million pairs drawn at random, skewed and slanted | equal within the noise |
| Products summed over the groups = present model (`atoms.Pair`) | 1e-14; equal masses = `groups.exchange`: 5e-16 |
| **Published: Ne-Ar plates** (Ho et al. 2016), with the products of the groups, sorted and added up again | shear stress within 2.7 %, heat flux within 2.4 %, as the present model. No independent test: the coefficients come from the same paper |
| Nuclei in = out | within 1e-4 in all cases with factor 2; 5e-4 at worst with narrower groups (new2, coarse mesh) |
| Energy and momentum that D loses = D2 gets | 1e-15 (energy); tested for both |
| No collisions | the present solver |
| One gas split in two halves behaves as the whole (promised in the design) | **not repeated with the groups**; the present model, whose sums the groups reproduce, has it within 1.5 % (stress) and 3 % (heat) |
| A trace of D | D2 as without D |
| Directions x 2, angles x 2, mesh / 1.5 (mine1, JT-60SA dense, mine3; Maxwellians at the gates) | changes at most 0.06 % |
| Tests | complete normal set: 566 passed, 1 skipped (needs an EIRENE run that is not there), 11 slow ones not run; 15 new in `tests/test_atomgroups.py` |

**Narrower groups** (change against a factor 2, in %):
| Case | factor | pumped | D pumped | n D | n D2 | T D | T D2 |
|---|---|---|---|---|---|---|---|
| box:mine1 | 1.41 | +0.28 | -0.30 | +0.76 | +0.93 | -0.82 | -0.77 |
| box:mine1 | 1.19 | +0.53 | -0.36 | +1.23 | +1.43 | -1.36 | -1.15 |
| jt60sa_subdivertor:dense | 1.41 | +0.41 | -0.35 | +0.92 | +1.09 | -1.08 | -1.20 |
| jt60sa_subdivertor:dense | 1.19 | +0.97 | -0.88 | +0.93 | +1.85 | -1.57 | -1.57 |
| box:mine3 | 1.41 | +0.55 | -1.30 | +0.05 | +2.31 | -1.21 | -1.60 |
| box:mine3 | 1.19 | +0.43 | -1.22 | +0.06 | +2.25 | -1.17 | -1.61 |

The answer changes only slowly with the factor: going from a factor 2 to 1.19 still moves densities by 1 to 2 %. In mine1 it moves towards the simulation in all six numbers. In JT-60SA dense the pumped share does too, but the D density and both temperatures move away, by about 1 %. In mine3 D pumped as D moves away (-0.3 to -1.5 %).

**Against the reasons to drop it** (design, section 5):
| Reason | Outcome |
|---|---|
| Conservation or a limit fails | no |
| Pumped nuclei worse than 2.5 % in any case, or worse on average | **on the line: new2 is -2.51 +- 0.05 %** (-4.6 % without groups). Average: better, 1.3 -> 0.6 % |
| D2 density in hot, mine1, mine2 and D density in mine1 not halved | halved and more: 11.5 -> 0.3, 12.8 -> 2.2, 12.7 -> 0.3, 15.5 -> 2.5 % |
| Narrower groups do not settle, or move away | **mixed.** Three cases settle down to a factor 1.19. new2 settles slowly at 1.41 (38 to 50 rounds; the first version gave up there, it now waits longer) and **not at 1.19**: it stops with an error, still 0.8 % per round. Where it settles, most numbers move towards the simulation, not all |
| More than 10 times the cost | no |

## Correction to the earlier note
**The temperature of D2 in the reference of `2026-12-26-atoms-results.md` was up to 6 % too low.** The simulation sampled before the collisions of a time step, and the step was set for 300 K gas. Now it samples half before and half after, with a step 4 times shorter.
Pumped share and densities hardly change (at most 0.5 and 0.7 %), T of D by up to -2.9 %. All numbers here, also "without groups", use the new reference. The largest error in T of D2, box:hot, still has about 0.3 % of time step in it.

## What is published and what is ours
- **Published:** products of a collision for any two masses (Bobylev & Gamba 2006); number of collisions from the exchange of momentum and energy (Bobylev et al. 2018); stress and heat flux (McCormack 1973); mixing of rounds (Anderson; Walker & Ni 2011).
- **Ours:** putting them together for groups of two gases; adding McCormack's difference evenly over s; the two formulas for stress and heat of a product; which group a reflected D goes to. I found no paper that does this combination.

## Not proven, and limits
- **No theorem** that entropy only grows or that the distribution stays positive.
- One rate for all speeds within a pair of groups; a D2 or D that was hit is known by a few moments only.
- **Dense gas:** see new2. Narrow groups with D2 alone have the same trouble there: a similar case settles in 29 rounds with a factor 1.41 and fails with 1.19.
- Cold fast beams in dense gas stay a weak point: groups go by temperature.
- **The choice of the factor is not automatic here** as `groups.solve_within` does for D2 alone; the user picks 2.0 or less.
- No `start`: a loop with EIRENE cannot yet continue from the last answer. Only `collisions="real"`, not EIRENE's rates.
- Not compared with run10 with plate 74 in this step, and not reviewed independently.

## Repeat
From the root, with env.sh: `atoms_groups_steps.py <case> 0.25 1 <folder>` (simulation), `atoms_groups_cases.py <folder> <now|2> all|new`, `atoms_groups_table.py <folder> 2`, `atoms_groups_measured.py`, `atoms_groups_converged.py`, `atoms_plates.py products`, all in `docs/research/reference_checks/`.
Output: `/scratch/leuven/380/vsc38070/claude_keep/atoms_groups/` (`final/`, `ref/`).
