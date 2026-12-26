# D atoms next to D2: results (2026-12-26)
Branch `av/atoms`, code `collisions/atoms.py` and `atomsweep.c`, design in `2026-12-26-atoms-design.md`. Nothing fitted; existing solver files unchanged. Local runs, no jobs.

## Answer
**It works: D from the gates, reflection, recombination to D2 at the walls, and D-D2 and D-D collisions.** Against our own particle simulation with the same cross sections and walls:
- **Pumped nuclei (D + D2): within 1 % in ten of eleven cases, 2.4 % low in the densest box.** Without collisions: 0.1 %.
- **D2 density is the weak point: 0.5 to 11 % too low**, worst with 5 eV atoms. Cause: the D2 is one gas here, so molecules heated by D heat all D2 around them. The temperature groups that solve
  this for D2 alone do not know D yet.
- Not compared with run10 (step 4): our geometry lacks plate 74, where D turns into D2, so a difference would not be about collisions.

## Two findings beyond the model
**1. EIRENE lets D collide with D2 up to 1.414 times as often as D2 with D** (rate per pair, above 0.4 eV; read back from `real10_all`, 17787 cells, `atoms_eirene_rates.py`). Up to 29 % of the energy and
momentum that D loses to D2 disappears. Cause: the masses on the reaction cards. In our JT-60SA test cases, using the higher rate both ways changes the pumped share by +1.7 % (medium) and +4.3 % (dense).

**2. D-D2 collisions matter, D-D collisions do not** (JT-60SA shape, D 1 eV and D2 300 K at both gates, D_on_W walls; change against "real"):
| | medium: pumped | D2 density | dense: pumped | D2 density |
|---|---|---|---|---|
| without D-D | +0.1 % | 0.0 % | 0.0 % | 0.0 % |
| without D-D2 | -2.4 % | +6 % | **-9.0 %** | **+27 %** |
| no collisions at all | -3.0 % | +8 % | -10.7 % | +30 % |
| EIRENE's rates | -0.1 % | -1.0 % | +1.7 % | -0.3 % |
| D-D2 cross section of the IAEA volume instead of Phelps | -0.5 % | +1.0 % | -1.8 % | +0.4 % |

The two cross sections differ by a factor 1.6 when cold and 2.8 at 5 eV, yet move the pumped share by less than 2 %. D arriving at the pump as D changes more (up to 6 %; EIRENE's rates: -6 to -11 %).

## Checks
| Check | Result |
|---|---|
| D nuclei in = out (one D2 = two D) | 1e-5 or better in the tests |
| No collisions: pumped nuclei must not depend on reflection, and equal the view factor model | the same for four wall rules, 0.05 % from view factors |
| No collisions: D per panel, fixed reflection of 0.6 | view factors, total within 0.1 % |
| Momentum and energy D gives = D2 gets | 1e-4 (with EIRENE's own rates: not, see above) |
| Uniform mixture, three cases: temperatures and speed in time, against particles | within 1 %; 5 eV atoms after three free flights 3 % |
| What leaves a collision, against pairs drawn at random (rate independent of speed) | velocity, temperature, stress, heat right within noise |
| Two halves of one gas = the gas, between plates | shear stress within 1.5 %, heat flux within 3 % |
| **Published:** Ne-Ar between plates, Boltzmann equation (Ho et al. 2016, Tables 2 and 5), three densities x three mixtures | **shear stress within 2.7 %, heat flux within 2.4 %** |
| All existing tests, unchanged | 434 passed as before, plus 22 new in `tests/test_atoms.py` (left out, known to fail before: `test_box_regression.py`, `test_every_choice_is_its_solver`) |

**Rooms with gates against particles** (`atoms_dsmc.py`; statistical error of the pumped share about 0.05-0.1 %; "medium": free path of D2 about 0.3 m):
| Shape, case | pumped nuclei | pumped as D | D density | D2 density |
|---|---|---|---|---|
| JT-60SA thin / medium / dense | -0.1 / -0.3 / -0.8 % | +0.2 / +1.1 / +3.2 % | 0.0 / -0.8 / -5.7 % | -0.6 / -3.8 / -7.5 % |
| step, medium | -0.4 % | +0.8 % | -1.0 % | -6.0 % |
| box thin / medium / dense | -0.2 / -0.9 / -2.4 % | +0.3 / +1.9 / +3.8 % | -0.1 / -2.0 / -5.9 % | -1.7 / -7.6 / -8.8 % |
| box, D at 5 eV / D at 1000 K / no reflection | -0.8 / -0.3 / +0.4 % | +2.2 / -0.6 / +1.0 % | 0.0 / -1.2 / -6.2 % | -11.3 / -0.5 / -4.9 % |
| box, medium, D2-D2 switched off in both | -1.0 % | +1.0 % | -2.8 % | -2.6 % |

The last row shows the cause of the D2 error: without D2-D2 collisions it drops from 7.6 to 2.6 %.

## What changed on the way
A plain Maxwellian after each D-D2 collision, as in EIRENE, failed the published test (shear stress up to 25 %, heat flux up to 39 % too low). The option "real" now keeps the part of stress and heat flux that the
Boltzmann equation leaves (McCormack's coefficients). The parts are published, the combination is ours. "eirene" still does what EIRENE does.

## Not covered
- **Hot D in dense cold D2**: the D2 density error above.
- **Thermal diffusion**: in a temperature gradient D and D2 separate more than here (Ne-Ar at delta 10: density change 0.389 / 0.395 against the published 0.321 / 0.464).
- **Direction after reflection**: cosine law, also in our particle simulation; EIRENE takes it from the table. Earlier estimate: about 5 % of the pumped flux. Not tested here.
- **Reflection chance itself**: binding energy uncertain, factor 2 or more below 10 eV.
- D-D2 cross section above 1 eV: Phelps interpolated it. Forward scattering is not modelled.
- Hot D2 from the gates together with D: one gas, no groups. No coupling with EIRENE for D; no plate 74.

## Cost
JT-60SA shape, 20 mm cells, 2 cores of a busy node: 13-30 s with collisions, 6 s without. D and D2 are solved in turn, 4-10 rounds. Cells of 14 or 28 mm, 48 directions, 8 angles to the plane or a ten times smaller tolerance change the pumped share by at most 0.1 %.

## Questions for you
1. Extend the temperature groups to D-D2? It would attack the D2 density error, but it is again a combination of our own.
2. Report the unequal D-D2 rates to the EIRENE developers, or first check the masses on your reaction cards?
3. Papers I could not get: list at the end of the design note.
