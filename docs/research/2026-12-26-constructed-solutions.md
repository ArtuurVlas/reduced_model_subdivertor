# Constructed exact solutions: does the solver find them, and how wrong are the collision models?

2026-12-26, branch `av/manufactured`. Reviewed and corrected on 2026-12-27.

**Corrections after the review.** The first version said three things that were wrong or too strong:
1. "The groups do not settle at Kn 0.4 and 0.2, this is the main thing to improve." Wrong. My stop criterion for imposed sources was at fault: it waited for every cell of every
   group, also one cell with almost no hot gas. The gas as a whole had settled after 6 to 9 rounds. Cases without a source never used that criterion.
2. "The solver does not return a wrong answer." Wrong for imposed sources. At Kn 0.1 from a cold start it returned a false state as converged, with 87 % of the hot gas missing.
   My own data already had this case. Now every group is checked for balance, and such a state is refused.
3. "Groups are 20 times better." Only true for this constructed case, and only because the source is divided over the groups by the model's own rule. See the box without source.

## Answer
1. **What this proves: the code solves its equations.** For BGK, Shakhov and ES-BGK the computed density, flow and temperature converge to the exact fields with second order in the
   mesh size at Kn 10, 1 and 0.1, on a square, an L-shaped room and the JT-60SA sub-divertor shape. The temperature groups do the same (Kn 10 to 0.2, square only).
   No error in the solver equations was found. What the test cannot see is listed at the end.
2. **At Kn 0.01 the order is about 1.65**, not 2. The cause is known (one collision rate per triangle) and the errors are small: 0.01 % on 10752 triangles.
3. **At diffuse walls the largest error is only first order** (one value per wall panel). Averages per triangle stay close to second order.
4. **What this does not prove: how wrong a collision model is in a real flow.** Part 2 compares the models with the exact Boltzmann integral, but only at the chosen distributions,
   which a large artificial source keeps in place. In the box without a source the errors are up to 4 times larger, and the ranking of the models is different.
5. **For the size of the model errors, use the box without source** (section "A flow without source"), and only for Maxwell molecules. Nothing here is about real D2.

## The idea
As with a manufactured solution in CFD: choose the answer, put it into the equation, and add what is left over as a source. Here the unknown is the full velocity
distribution f(x, v), so density, flow, temperature, stress and heat flux are all known exactly.

    v . grad f = C(f) + S        choose f*, then  S = v . grad f* - C(f*)

- **Part 1:** C is our own collision model. After refinement the error must go to zero. This tests the code, not the physics.
- **Part 2:** C in the source is the exact Boltzmann integral, but the solver still uses its own model. After refinement an error stays: that is the error of the model.

The method for transport codes is from Pautz [1], the form of f* (drifting Maxwellians that vary in space) follows Rossmanith & Sar [2]. Part 2 combines this with known exact
collision integrals. I found no paper that does this for stationary 2D cases (short search), so **treat part 2 as our own combination**.

Kn = v0 / (collision rate x room size), v0 = sqrt(2kT/m), with the BGK rate. All chosen solutions were fixed before the errors were seen. No number was tuned.

## Part 1: the solver against its own equations
Chosen: two gases that stream through each other, with density, flow and temperature that change by order one over the room. Far from equilibrium everywhere.

![convergence](2026-12-26-constructed-convergence.png)

Unit square, 48 directions, 20 speeds, 10752 triangles. Rms error in % (order of the last refinement):

| model | Kn | density | flow x | temperature |
|---|---|---|---|---|
| BGK | 10 | 0.0024 (2.00) | 0.0015 (2.00) | 0.0008 (1.99) |
| BGK | 1 | 0.0024 (2.00) | 0.0015 (2.00) | 0.0008 (1.99) |
| BGK | 0.1 | 0.0029 (1.95) | 0.0017 (1.97) | 0.0015 (1.97) |
| BGK | 0.01 | 0.0109 (1.64) | 0.0053 (1.76) | 0.0080 (1.65) |
| Shakhov | 0.01 | 0.0086 (1.68) | | 0.0055 (1.71) |
| ES-BGK | 0.01 | 0.0093 (1.66) | | 0.0059 (1.71) |

At Kn 10 to 0.1 Shakhov and ES-BGK are practically the same as BGK. The coarsest mesh (42 triangles) already gives 0.6 to 1 %.

- **Kn 0.01.** With one rate per triangle an error (rate of the triangle - local rate) x (distance from equilibrium) is left, which is first order while triangles are thicker
  than a free path. Check: with a local Maxwellian, or with uniform density, the order is 2.0 again. With 43008 triangles the order climbs to 1.7 to 1.8.
  Stress and heat flux suffer more: order 1.3 to 1.4 at Kn 0.01, 1.7 to 1.8 at 0.1, 2 above that.
- **Directions and speeds.** The error falls faster than any power: 8 to 10 directions and 8 speeds are enough *for this smooth f*. With diffuse walls f jumps in direction
  and the error falls with the square of the number of directions: 0.20 % at 12, 0.011 % at 48, 0.003 % at 96.
- **Diffuse walls** on three sides (ES-BGK, Kn 10, 1, 0.1): averages per triangle order 1.9 to 2.0, rms inside triangles 1.5, largest error 1.0 (0.24 % on the finest mesh).
- **Other shapes** (ES-BGK, Kn 1 and 0.1): order 1.85 to 2.0 in the L-shaped room and the JT-60SA shape. Exception: the last temperature step in the JT-60SA shape has order
  1.6 to 1.8, at an error of 0.001 %; not investigated.
- **Acceleration** gives the same answer as plain iteration at all four Kn, with 44 instead of 537 sweeps at Kn 0.01. Plain iteration stops too early there: tolerance 1e-6
  leaves a true error of about 1e-4.
- **Temperature groups** (cold + hot gas, real D2 rates): order 1.8 to 2.05 at Kn 10 to 0.2. At Kn 0.1 only up to 672 triangles, order 1.7 to 2.0. A cold start at Kn 0.1 fails; it
  has to be reached step by step from a higher Kn.

The sub-divertor shape with ES-BGK at Kn 1, 2800 triangles. The largest difference is about 0.01 %:

![fields](2026-12-26-constructed-fields.png)

## Part 2: the models against the exact Boltzmann integral
**Is it sound?** Partly. Subtract the two equations, with d = computed - chosen:

    v . grad d - [C(f* + d) - C(f*)] = C(f*) - Q(f*)        C: our model, Q: Boltzmann

The source has dropped out: its size does not disturb the comparison. What is left is the model error **at the chosen f***, carried through the room. So the number is right for f*,
and holds for a real case only as far as f* looks like the real distribution. The source is as large as the streaming term in all cases but the shock, so these are not natural flows.
The source also decides how far the gas is from equilibrium, and so how large the model error can become. Read the table as a comparison at the chosen f*, not as the error in a real flow.

**The exact integral** is for Maxwell molecules (collision rate independent of speed) with even scattering. Viscosity is the same in all models. The implementation was checked:
a Maxwellian returns itself (1e-15), number, momentum and energy are conserved, moments agree with 4 million counted collisions, and two independent formulas agree.

Cases: **near** equilibrium; **opening**: a beam that enters cold gas, spreads and dies out; **hot**: the same with 10 % gas of 8 times the temperature; **BKW**: the known exact
solution [3], only the speeds are off; **shock**: oblique Mach 2 wave (Mott-Smith form, own derivation).

Rms error of averages per triangle in %, density / temperature. "Mesh" = error with the model's own source. "None" = no collisions at all.

| case, Kn | BGK | Shakhov | ES-BGK | mesh | none |
|---|---|---|---|---|---|
| near 10 | 0.015 / 0.016 | 0.007 / 0.009 | 0.0002 / 0.0002 | 0.0001 / 0.0000 | 0.03 / 0.04 |
| near 1 | 0.10 / 0.10 | 0.04 / 0.05 | 0.001 / 0.002 | 0.0001 / 0.0000 | 0.34 / 0.44 |
| near 0.1 | 0.30 / 0.30 | 0.10 / 0.11 | 0.007 / 0.008 | 0.0001 / 0.0001 | 3.4 / 4.4 |
| opening 10 | 0.08 / 0.06 | 0.014 / 0.007 | 0.02 / 0.01 | 0.003 / 0.0004 | 0.23 / 0.09 |
| opening 1 | 0.33 / 0.21 | 0.07 / 0.03 | 0.11 / 0.06 | 0.003 / 0.0004 | 1.3 / 0.34 |
| opening 0.1 | 0.55 / 0.53 | 0.09 / 0.06 | 0.15 / 0.10 | 0.013 / 0.005 | 2.7 / 0.42 |
| hot 10 | 0.46 / 0.65 | 0.43 / 0.58 | 0.25 / 0.37 | 0.0001 / 0.001 | 0.15 / 0.28 |
| hot 1 | 2.3 / 3.4 | 2.4 / 3.2 | 1.3 / 1.9 | 0.0002 / 0.001 | 0.94 / 1.9 |
| hot 0.1 | 2.8 / 3.5 | 3.4 / 4.7 | 1.1 / 1.7 | 0.001 / 0.003 | 1.4 / 3.5 |
| BKW 10 | 0.03 / 0.04 | 0.03 / 0.04 | 0.03 / 0.04 | 0.0002 / 0.0001 | 0.14 / 0.20 |
| BKW 1 | 0.19 / 0.26 | 0.20 / 0.26 | 0.18 / 0.23 | 0.0003 / 0.0001 | 1.4 / 2.0 |
| BKW 0.1 | 0.62 / 0.77 | 0.70 / 0.83 | 0.45 / 0.54 | 0.0004 / 0.0004 | 14 / 25 |
| shock 0.3 | 2.0 / 1.1 | 0.25 / 0.32 | 0.63 / 0.36 | 0.0002 / 0.0002 | 6.2 / 6.8 |
| shock 0.1 | 2.9 / 2.4 | 0.44 / 0.39 | 1.0 / 1.0 | 0.004 / 0.004 | 16 / 20 |

("None" was run on the mesh with 2688 triangles, the rest on 10752. Between those two meshes the model errors
change by less than 5 % of their value, for the opening by up to 25 %. ES-BGK near equilibrium at Kn 10 is too small to separate from the mesh error.)

- **ES-BGK is best near equilibrium and for BKW, Shakhov for the cold beam and the shock.** BGK is clearly worst where heat flux matters. No model wins everywhere.
- The shock is the most natural case (source 0.3 of the streaming term, about 1 in the others).
- **Hot gas in cold gas is the weak point.** Locally the temperature is off by up to 20 % (BGK, Shakhov) and 11 % (ES-BGK) at Kn 0.1. At Kn 10 and 1 all three give a worse density
  than leaving collisions out (in this case; for the box without source see below). My reading, not shown separately: most collisions are cold with cold and leave cold gas
  cold, but a model with one temperature warms those molecules too.
- Opening at Kn 0.1: the local errors (up to 3 % for BGK) are less certain, because the mesh error is up to 0.2 % there.

**Temperature groups**, case hot, cold gas and hot gas each in their own group (rerun on 2026-12-27 with the corrected criterion). Rms error in %, density / temperature of the whole gas:

| Kn | triangles | groups | own source (mesh error) | ES-BGK without groups |
|---|---|---|---|---|
| 10 | 2688 | 0.010 / 0.016 | 0.0005 / 0.005 | 0.25 / 0.37 |
| 1 | 2688 | 0.054 / 0.084 | 0.0005 / 0.006 | 1.3 / 1.9 |
| 0.4 | 2688 | 0.065 / 0.098 | 0.0007 / 0.008 | not run |
| 0.2 | 2688 | 0.041 / 0.064 | 0.005 / 0.013 | not run |
| 0.1 | 672, 2688 | **does not settle in 60 rounds** | **settles on a false state, refused** | 1.1 / 1.7 |

- **Do not quote the small group errors as the accuracy of the groups.** The source is divided over the two groups with the rule of the model itself, at 2.8 T0, and there is one Maxwellian
  per group. Same total source, divided at 2 T0 instead: at Kn 1 the error grows from 0.05 / 0.10 to 0.32 / 2.3 % (168 triangles). At 4 or 6 T0: 0.09 / 0.2 %.
- **Kn 0.1 is a real failure**, but of the constructed case. The imposed source is negative in places. A hot group that starts too thin becomes negative there, is cut to zero, and stays empty.
  On 168 triangles it does settle at Kn 0.1 when it starts from Kn 0.2, but there Kn 0.2 from a cold start gives the false state.
- **Without a source this was not seen.** The source of a group is then never negative. I restarted six JT-60SA cases (Kn 0.4 to 0.05, D2 rates) with the hot groups emptied or ten times too full:
  always the same answer, within 1e-5 in every cell. The reviewer did the same with 17 cases. Tested, not proven.

**The check that was missing.** `groups.solve` now adds up for every group: in + source + made by collisions - lost by collisions - out. Right results close to 5e-4 of what passes through
(33 cases with groups without a source, tolerance 1e-4; 1e-3 at tolerance 1e-3), false states are 4 to 7 % off. More than 1 % gives a warning, and with an imposed source an error. A second number tells how
much of the collisions of a group was in cells cut to zero: right 5e-4 at most, false 60 to 110 %. Imposed cases now stop when the whole gas is steady *and* every group closes.

## A flow without source
This is the case to use for the size of the model errors. The reviewer proposed it; it is now a benchmark: script `hot_beam_box.py`, particle code `hot_beam_box.c`,
stored fields with their statistical error `tests/data/hot_beam_box.json`, test `tests/test_hot_beam_box.py`.

Unit square, cold gas (n0, T0) outside all four open sides. Through the left side also a hot beam: 0.1 n0, 8 T0, drift 1.8 v0. Maxwell molecules. Nothing is imposed inside.
There is no exact formula, so the reference is a particle simulation of the Boltzmann equation. Rms error in % of 10 x 10 block averages, density / temperature:

| Kn | no collisions | BGK | Shakhov | ES-BGK | groups, limit 2.8 | ratio 2 | ratio 1.41 |
|---|---|---|---|---|---|---|---|
| 10 | 0.31 / 0.54 | 0.90 / 1.2 | 0.64 / 0.90 | 0.48 / 0.65 | 0.05 / 0.14 | 0.04 / 0.14 | 0.04 / 0.14 |
| 1 | 3.3 / 4.9 | 5.7 / 7.3 | 4.1 / 5.6 | 3.2 / 3.9 | 0.61 / 0.62 | 0.39 / 0.42 | 0.26 / 0.25 |
| 0.3 | 13 / 15 | 9.8 / 13 | 6.6 / 8.9 | 4.8 / 5.4 | 1.9 / 1.9 | 1.2 / 1.5 | 0.53 / 0.61 |
| 0.1 | 37 / 34 | 10 / 13 | 5.5 / 7.5 | 3.0 / 2.9 | 2.3 / 2.2 | 2.1 / 2.7 | 0.91 / 1.1 |

- **Groups are better than ES-BGK at every Kn**, but the gain depends on Kn: about 5 to 12 times at Kn 10, 5 to 9 at Kn 1, 2.5 to 4 at Kn 0.3 and 1.1 to 1.5 at Kn 0.1 with groups a factor 2
  or more wide. Narrower groups (1.41) are still about 3 times better at Kn 0.1.
- ES-BGK is the best model with one temperature everywhere, BGK the worst. At Kn 10 all three are worse than leaving collisions out; at Kn 1 only BGK and Shakhov; below that never.
- The errors do not depend on the mesh or the directions of the solver (less than 0.05 percentage points between 672 and 2688 triangles, 24 and 48 directions).

**Is the reference right?** Two independent codes: mine fills strips of gas outside the walls and pairs molecules with a probability, the reviewer's samples the flux and draws a number of pairs.
Difference between the two codes, and other settings in mine, rms in % for density / temperature:

| check | Kn 10 | Kn 1 | Kn 0.3 | Kn 0.1 |
|---|---|---|---|---|
| statistical error of the reference | 0.02 / 0.03 | 0.03 / 0.02 | 0.02 / 0.02 | 0.02 / 0.02 |
| reviewer's code (chance alone: about 0.04) | 0.05 / 0.04 | 0.04 / 0.04 | 0.04 / 0.05 | 0.07 / 0.08 |
| time step twice as large (chance: 0.04) | 0.04 / 0.04 | not done | 0.04 / 0.04 | **0.13 / 0.15** |
| cells twice as large (chance: 0.04) | 0.05 / 0.05 | not done | 0.03 / 0.04 | 0.04 / 0.05 |
| a quarter of the particles (chance: 0.04) | not done | not done | not done | 0.04 / 0.04 |

- At Kn 10, 1 and 0.3 the reference is right within its statistical error, as far as these checks can see. For Kn 1 the step and the cells were not varied; both neighbours pass.
- **At Kn 0.1 the time step matters.** The mean density changes by 0.26 % from step 0.01 to 0.005 and by 0.12 % from 0.005 to 0.0025: first order. The reference uses 0.0025, so about
  0.12 % can be left. Extrapolating to step zero did not bring it closer to the reviewer's code. The reviewer halved the step once more (0.00125, 6 runs): density +0.070 %, temperature -0.063 % (+-0.017), as expected for first order. Count on 0.15 % at Kn 0.1; the smallest model error there is 0.9 %.
- Not checked: a third method, or published values for this case. Both codes use the same assumptions (Maxwell molecules, even scattering, the same gas outside).

## What this does not show
- Real D2 molecules do not collide as Maxwell molecules. The size of the model error for D2 can differ.
- f* is smooth. Real gas behind an opening arrives from half of the directions only, with sharp shadow edges. That is not tested; there the solver needs more directions.
- The beam and the hot gas are drifting Maxwellians. With one Maxwellian per group the hot case suits the groups model, so its result there is favourable.
- Part 1 cannot see an error that the solver and the source share: the formula of the collision rate, the D2 rate, v0 and the constants, the points for speed and direction, the mesh and its
  normals. For the groups also `exchange`, which decides what goes from group to group: the source calls the same function.
- Not covered at all: walls at another temperature than T0, the pump, partly open gates, T_reflect, jumps in f, groups together with walls.
- Large pressure ratios are not in these cases. The literature benchmarks remain necessary.

## Method details
- Default behaviour of the solver is unchanged: 44 result arrays bit-identical before and after adding the source, and 616 arrays
  of the cases without a source before and after the balance check.
- The source is integrated with the element functions. Pautz warns that point values change the observed order.
- The test is sensitive: a collision rate wrong by 1 % is noticed, and two mistakes in my own test code showed up as errors that did not converge.
- Code: `collisions/manufactured.py`; new optional argument `imposed` in `collisions/dvm.py`, `groups.py`; tests: `tests/test_manufactured.py`.
- Scripts: `docs/research/reference_checks/manufactured_*.py`. Data: `/scratch/leuven/380/vsc38070/claude_keep/manufactured/` (not backed up). `groups_boltzmann.jsonl` there is
  replaced: its Boltzmann rows have an error in the test code (fixed), its "own" rows used the old stop criterion. `groups_boltzmann2.jsonl` also used the old criterion;
  use `groups_boltzmann3.jsonl`.

## Sources
1. Pautz 2001, LA-UR-01-1487, https://www.osti.gov/servlets/purl/775968 (read). Cites Salari & Knupp 2000 for the method (not read).
2. Rossmanith & Sar, arXiv 2509.21832 (read: the manufactured solutions, eq. 75 and 215).
3. Gamba, Haack, Hauck & Hu, arXiv 1610.00397 (read: eq. 4.4 and 4.5, the solution of Bobylev and Krook & Wu).
4. From memory, not read: Mott-Smith 1951 (shock), Bobylev's Fourier form of the integral. Both were checked numerically.
