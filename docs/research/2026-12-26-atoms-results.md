# D atoms next to D2: results (2026-12-26)
Branch `av/atoms`, code `collisions/atoms.py` and `atomsweep.c`, design in `2026-12-26-atoms-design.md`. Nothing fitted. Local runs, no jobs.
**Corrected after two independent reviews (2026-12-26):** what changed is marked [corrected] and [corrected 2].

## Answer
**It works: D from the gates, reflection, recombination to D2 at the walls, and D-D2 and D-D collisions.** Against our own particle simulation with the same cross sections and walls:
- **Pumped nuclei (D + D2): within 2.5 % in all 14 cases** [corrected]. The first version said "within 1 % in ten of eleven". That does not carry over: three new cases chosen by the reviewer
  after the model was finished give -1.9, -2.3 and -1.9 %. Without collisions: 0.1 %.
- **Weak point 1, D2 density: 0.5 to 12 % too low**, worst with fast atoms. Part of the cause: the D2 is one gas here, so molecules heated by D heat all D2 around them. The temperature groups that
  solve this for D2 alone do not know D yet.
- **Weak point 2, D density: up to 15 % too low** [corrected: was not named]. Worst when fast and slow D are together (case mine1). It comes from the D-D2 collisions: without them the model is right. See "Why D is too thin".
- **Compared with run10 (step 4, with plate 74): collisions raise the pumped share by 13 % (D2-D2) and 23 % (all) in the model, 13 % and 25 % in EIRENE.** This relative rise is the test of
  the collision model. The pumped share itself, 2.5-4.4 % too high, is not [corrected 2]: it depends on the directions in which D and D2 come through the gates, which we do not put in, and is **uncertain by about 5 %** without them.
  D turned into D2 at plate 74 and at the pump is 18-41 % too high, also without collisions.

## Two findings beyond the model
**1. EIRENE with the reaction cards that SOLPS writes by default lets D collide with D2 up to 1.414 times as often as D2 with D** [corrected: this is not a property of EIRENE's BGK scheme]. Rate per pair, above 0.4 eV.
- Cause: the rate is scaled with (mass on the card) / (mass of the particle that flies) (`xstel.f`, ADDT), and the cards "R-H-H2 2 1" and "R-H2-H 1 2" (`uinprprc.F:99-104`) give 1 one way and 1/4 the other.
  Not meant: `modbgk.f:819` "must be symmetric to make also the collision rates symmetric"; EIRENE's manual (chap2b4) calls the two rates equal.
- Read back with `atoms_eirene_rates.py`. The count depends on the file, which the first version did not name. `real10_all/b2mn.exe.dir/fort.13`, written by that run: **17787 cells, all ratios at most 1.414**.
  `real10_all/fort.13`, the start file copied from run10 (byte for byte the same): **13544 cells, one odd cell of 20.08**, all others at most 1.414.
- Of the energy that D loses to D2, 29 % does not arrive (medium and dense test case; the reviewer finds the same for run10, 130.5 kW lost and 92.6 kW received, from rates and target moments, not from a tally of EIRENE).
- What it does to the pumped share in our JT-60SA test cases, against EIRENE's rates as they are, medium / dense [corrected: only the first line was given]:
  isotope factor 1 both ways (the higher rate for both, an upper end): +1.7 / +4.3 %; **factor 1/2 both ways (what cards with the two masses swapped would give): +1.0 / +2.1 %**.
- **Corrected cards have not been run in EIRENE.** These are numbers of our model.

**2. D-D2 collisions matter; D-D collisions only when there are many D** [corrected] (JT-60SA shape, D 1 eV and D2 300 K at both gates, D_on_W walls; change against "real"):
| | medium: pumped | D2 density | dense: pumped | D2 density |
|---|---|---|---|---|
| without D-D | +0.1 % | 0.0 % | 0.0 % | 0.0 % |
| without D-D2 | -2.4 % | +6 % | **-9.0 %** | **+27 %** |
| no collisions at all | -3.0 % | +8 % | -10.7 % | +30 % |
| EIRENE's rates | -0.1 % | -1.0 % | +1.7 % | -0.3 % |
| D-D2 cross section of the IAEA volume instead of Phelps | -0.5 % | +1.0 % | -1.8 % | +0.4 % |

"D-D does not matter" rests on these two cases, with 8 % as many D as D2. In the box with 55 % (mine3), leaving out D-D changes the pumped share by -1.8 % and D pumped as D by -2.9 %.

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
| **Published:** Ne-Ar between plates, Boltzmann equation (Ho et al. 2016, Tables 2 and 5), three densities x three mixtures | **shear stress within 2.7 %, heat flux within 2.4 %**. No independent test any more [corrected]: the first form failed here, and the coefficients of the final one come from the same paper |
| All existing tests, unchanged | 434 passed as before, plus 22 new in `tests/test_atoms.py` and 23 in `tests/test_plate.py`. Left out: `test_box_regression.py` (failed before this work) and `test_every_choice_is_its_solver` [corrected: no real failure, it asked for equal last digits with 2 threads; fixed in 7f24bd6 on av/collision-research] |

**Rooms with gates against particles** (`atoms_dsmc.py`; statistical error of the pumped share about 0.05-0.1 %; "medium": free path of D2 about 0.3 m):
| Shape, case | pumped nuclei | pumped as D | D density | D2 density |
|---|---|---|---|---|
| JT-60SA thin / medium / dense | -0.1 / -0.3 / -0.8 % | +0.2 / +1.1 / +3.2 % | 0.0 / -0.8 / -5.7 % | -0.6 / -3.8 / -7.5 % |
| step, medium | -0.4 % | +0.8 % | -1.0 % | -6.0 % |
| box thin / medium / dense | -0.2 / -0.9 / -2.4 % | +0.3 / +1.9 / +3.8 % | -0.1 / -2.0 / -5.9 % | -1.7 / -7.6 / -8.8 % |
| box, D at 5 eV / D at 1000 K / no reflection | -0.8 / -0.3 / +0.4 % | +2.2 / -0.6 / +1.0 % | 0.0 / -1.2 / -6.2 % | -11.3 / -0.5 / -4.9 % |
| box, medium, D2-D2 switched off in both | -1.0 % | +1.0 % | -2.8 % | -2.6 % |
| **box, chosen by the reviewer, not used while building** [corrected] | | | | |
| mine1: D of 3 eV and 3000 K, D2 of 900 and 300 K, reflection 0.5, pump 0.1 | **-1.9 %** | +2.1 % | **-15.4 %** | -12.4 % |
| mine2: D of 5 eV at one gate, D2 3e19, pump 0.5 | **-2.3 %** | +3.6 % | -1.4 % | -12.3 % |
| mine3: many D (3e19, 5000 K), reflection 0.8, pump 0.2 | **-1.9 %** | +3.6 % | -0.3 % | -8.3 % |

D2-D2 switched off: the D2 error drops from 7.6 to 2.6 %, so most of it there is hot D2 mixing with cold D2.
The three last cases are repeated here with our own scripts; the reviewer's own particle simulation gives the same (pumped -1.7 / -2.3 / -1.9 %).

**Why D is too thin (mine1).** With D-D2 only: D density -21 %, pumped -4.4 %. The reviewer's likely cause, one D-D2 rate for slow and fast D (marked by him as not proven), is **not the main one**: with a rate that is the same at every speed, in
model and simulation, the error stays (-17 % with all collisions, -25 % with D-D2 only). For such a rate the number of collisions and the exchange of momentum and energy are right by construction. What is
left is the shape: a slow D that collides comes back from one distribution at the mean temperature of all D, so on average much faster, and leaves sooner. Found by elimination, not shown directly.

## Inner plates, and run10 against EIRENE (step 4)
**What plate 74 is in EIRENE:** from (2224, -2643) to (2449, -2886) mm, wall to wall. TRANSP 0.5 on both sides: half of what arrives flies straight on. The other half meets a wall like all others: 812 K, 10 % of the D
reflected with 10 % of the energy, the rest comes back as D2, nothing pumped. **The pump (103) is such a plate too:** 14 mm before the wall, open at both ends, catches 5 % in front, not seen from behind (TRANSP 0 / 1).

**In the code:** `[[plate]]` in the geometry file: points, `through` (a number or [front, back]), optional `role = "pump"`. Works for D2 and D, with every choice of collisions. `jt60sa_subdivertor_run10_plates.toml` has both.
The view factor model, `moc.py` and `fluid.py` refuse plates. Without a plate: the same result to the last bit without collisions, within 1e-11 with (rounding: the compiler orders the sums differently).

| Check of the plate alone | Result |
|---|---|
| Fully open plate = no plate, same mesh | 1e-6 (D2), 1e-4 (with D) |
| Gas in equilibrium with the walls stays uniform (exact), through 0 / 0.5 / 0.9, three collision models | 3e-4 |
| Nuclei in = out, arriving = turned + sent back on both sides | 1e-4 |
| A part closed off by a plate, with no gas coming in there | with collisions a clear error message [corrected 2: crashed, also with D2 alone]; without collisions density 0 |
| No collisions, against particles: half open plate across the box; bent plate 0.8 / 0.1 with a free end plus a free-standing pump plate | **all exits and densities within 0.3 %** |
| The same two with collisions ("medium") | pumped -0.4 / -0.4 %, D2 density -6.3 / -6.3 %, D density -1.8 / -3.2 %: as without plates |

**run10, frozen plasma** (`run10_atoms.py`, `real10_none / _only_d2d2 / _all`; EIRENE's default cards, so its unequal D-D2 rates; 20 mm cells, 14 mm gives the same). In go the D and D2 that EIRENE counts at the gates in that
same run (they differ per column), nothing else.
Difference of the model with EIRENE; statistical error of EIRENE's pumped share 1.4 / 1.4 / 0.8 %. Nothing adjusted.
| | no collisions | only D2-D2 | all |
|---|---|---|---|
| **pumped nuclei, model / EIRENE, % of what comes in** | 4.40 / 4.23 (**+4.0 %**) | 4.98 / 4.77 (**+4.4 %**) | 5.41 / 5.28 (**+2.5 %**) |
| up through gate 1 / gate 2 | -2.0 / +5.8 % | -1.7 / +5.8 % | -1.1 / +5.2 % |
| D pumped as D (3 % of the pumped nuclei) | **+36 %** | **+42 %** | **+28 %** |
| D up through gate 1 / gate 2 | -14 / -1 % | -13 / -6 % | -14 / -1 % |
| D turned into D2 at walls / plate 74 / pump | -4 / **+30** / **+35** % | -4 / **+21** / **+41** % | -3 / **+18** / **+27** % |
| D density above / below plate 74 | -4 / +20 % | -5 / +7 % | -13 / +12 % |
| D2 density / temperature | -3.7 / +1.0 % | -0.1 / +0.5 % | -4.3 / +0.5 % |
| D temperature | +2 % | +1 % | +16 % |

**Where it comes from.** Without collisions every flight is a straight line, so that column can be checked exactly (`run10_torus.py`, a separate ray tracer):
- As a straight channel it gives the numbers of our model (pumped 4.40 %, D at plate 74 5.12 against our 5.14 %). So the solver is right here.
- **The torus** lowers the pumped share by 2.3 %. Our channel does not have it.
- **D behind plate 74 is not explained by the torus** (+34 % at the plate, +43 % at the pump). In EIRENE more D is stopped beside gate 1 (+9 %) and less gets deep.

**The directions at the gates** [corrected 2: the first version said they were not recorded, and explained the +4.0 % as "torus + direction of the D". Both were wrong.]
- *Measured* in EIRENE (`run10_tilt.py`, momentum per triangle in fort.46, last iteration, so no error bar; the reviewer finds the same). First 3 cm below the gate, minus: to smaller R, plus: to larger R; at both gates
  EIRENE's gas moves in under the dome. Ours comes in without a tilt:
  | no collisions / only D2-D2 / all | gate 1, EIRENE | gate 1, model (no / all) | gate 2, EIRENE | gate 2, model (no / all) |
  |---|---|---|---|---|
  | D: net flux along the gate / net flux down | **-0.48** / -0.60 / -0.64 | -0.04 / -0.05 | **+0.42** / +0.51 / +0.43 | +0.10 / +0.09 |
  | D2: flux along the gate, mm per nucleus that comes in | **-5.0** / -4.5 / -3.4 | +1.2 / +1.1 | **+8.5** / +7.6 / +8.0 | +0.7 / +0.7 |

  (D2 as flux along alone, because more D2 goes up than down. The D2 includes what comes back from the walls, so this is not purely the inflow.)
- *Fitted by the reviewer*, no collisions, in the torus: place and angle of the D at the gates fitted only to that momentum of D, not to the walls. The error of D at plate 74 then drops from +34 % to between +12 and +17 %,
  at the pump from +43 % to +11 or +12 %, and **that of the pumped share becomes -2.2 to -2.7 %** (statistics 1.5 %). A single drift for all D makes plate 74 worse (about +56 %): it takes more D at flat angles and another spread along the gate.
- *Trial by the reviewer*, not fitted: D2 tilted by 0.8 thermal speeds moves the pumped share by **+7 points**, to +4.7 %, and mends most of the split over the gates (-3.2 / +3.8 to -0.8 / +0.7 %).
- *Guessed*: that the same holds with collisions. The tilt is there in all three runs; nothing was fitted for the other two.
- So the small errors in the pumped share are partly luck: errors of several per cent with both signs cancel. **"+2.5 %" with all collisions does not prove the collision model.** The better test is the relative rise by
  collisions, +13 / +23 % against +13 / +25 % in EIRENE: the error of the directions is mostly in both runs and drops out. "Mostly" is an assumption too.

Other differences:
- **The energy of the D is only known as a mean.** Two temperatures instead of one, same flux and energy: pumped +2.0 instead of +2.5 %, but D density +19 instead of -6 % and D up through gate 2 +12 instead of -1 %.
  So the D rows of the column "all" say little about the collision model.
- Also different: a reflected D leaves with the cosine law here, by the table in EIRENE (AINTEG 0); it concerns the 10 % reflected.
- Without plate 74 the pumped share would be +7.9 instead of +2.5 % off: the plate had to be in.
- With factor 1/2 both ways for D-D2 the model pumps 2.2 % more in run10 than with EIRENE's default cards. Not run in EIRENE.

## What changed on the way
A plain Maxwellian after each D-D2 collision, as in EIRENE, failed the published test (shear stress up to 25 %, heat flux up to 39 % too low). The option "real" now keeps the part of stress and heat flux that the
Boltzmann equation leaves (McCormack's coefficients). The parts are published, the combination is ours. "eirene" still does what EIRENE does.

**In rooms with gates the plain Maxwellian did about as well** [corrected: was left out]. Pumped nuclei, plain | final form:
| box thin / medium / dense | hot / cool / no reflection | JT-60SA thin / medium / dense | mine1 (we repeated) / mine2 / mine3 (reviewer) |
|---|---|---|---|
| -0.3 / -0.4 / **+1.3** \| -0.2 / -0.9 / **-2.4** % | -0.5 / +1.0 / +2.1 \| -0.8 / -0.3 / +0.4 % | 0.0 / +0.2 / +2.3 \| -0.1 / -0.3 / -0.8 % | +4.9 / -1.9 / +2.6 \| -1.9 / -2.3 / -1.9 % |

The final form is better in five of these twelve cases, worse in four, equal within the noise in three. Reasons to keep it: stress and heat flux between plates, and the largest error (2.4 against 4.9 %).
**Not guaranteed for the final form:** a distribution that is positive everywhere, and an entropy that only grows (H-theorem). Bobylev et al. prove both for the plain Maxwellian; the added heat flux breaks the proof.

## Not covered
- **Hot D in dense cold D2**: the D2 density error above.
- **Thermal diffusion**: in a temperature gradient D and D2 separate more than here. Ne-Ar plates, equal parts, density change at the plate, Ne / Ar, against the published one [corrected: only delta 10 was given]:
  delta 0.1 +56 / +25 %, delta 1 +28 / -3 %, delta 10 +21 / -15 %; temperature jump at delta 0.1 +16 / +13 %. At delta 0.1 these are small changes, and McCormack's own model has similar errors.
- **Errors in the cross sections, even scattering or the cosine law**: shared by model and all particle simulations here, so no test can show them.
- **Direction after reflection**: cosine law, also in our particle simulation; EIRENE takes it from the table. Earlier estimate: about 5 % of the pumped flux. Not tested here.
- **Reflection chance itself**: binding energy uncertain, factor 2 or more below 10 eV.
- D-D2 cross section above 1 eV: Phelps interpolated it. Forward scattering is not modelled.
- Hot D2 from the gates together with D: one gas, no groups. No coupling with EIRENE for D. No torus. **Directions of D and D2 at the gates** are not taken over from EIRENE.

## Cost
JT-60SA shape, 20 mm cells, 2 cores of a busy node: 13-30 s with collisions, 6 s without. D and D2 are solved in turn, 4-10 rounds. Cells of 14 or 28 mm, 48 directions, 8 angles to the plane or a ten times smaller tolerance change the pumped share by at most 0.1 %.

## Questions for you
1. Extend the temperature groups to D-D2? It would attack the D2 density error, but it is again a combination of our own.
2. The unequal D-D2 rates come from cards that SOLPS writes by default. Run EIRENE once with swapped masses (needs a job), or report it to the developers first?
3. For a sharper test in run10, after the benchmarks: feed in the directions at the gates, for D and D2. fort.46 has the mean flow now; a spectrum by angle and the energy of the D need one more EIRENE run (a job).
4. Papers I could not get: list at the end of the design note.
