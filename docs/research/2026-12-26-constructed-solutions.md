# Constructed exact solutions: does the solver find them, and how wrong are the collision models?

2026-12-26, branch `av/manufactured`. Not reviewed yet.

## Answer
1. **The solver solves its equations.** For BGK, Shakhov and ES-BGK the computed density, flow and temperature converge to the exact fields with second order in the mesh
   size at Kn 10, 1 and 0.1, on a square, an L-shaped room and the JT-60SA sub-divertor shape. The temperature groups do the same. No error in the solver was found.
2. **At Kn 0.01 the order is about 1.65**, not 2. The cause is known (one collision rate per triangle) and the errors are small: 0.01 % on 10752 triangles.
3. **At diffuse walls the largest error is only first order** (one value per wall panel). Averages per triangle stay close to second order.
4. **Against the exact Boltzmann collision integral** (Maxwell molecules only), without hot gas: Shakhov and ES-BGK are within about 1 % (rms), BGK within 3 %.
   With 10 % hot gas in cold gas they are off by 0.3 to 5 % (rms) and up to 20 % locally. Two temperature groups bring that down to 0.1 % or less at Kn 10, 1 and 0.4, but
   **the groups do not converge for this case at Kn 0.2 and 0.1**, and at Kn 0.4 only on the coarser mesh.
5. This says nothing yet about real D2, and point 4 depends on the chosen distributions. See "What this does not show".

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
  than leaving collisions out. My reading: most collisions are cold with cold and leave cold gas
  cold, but a model with one temperature warms those molecules too.
- Opening at Kn 0.1: the local errors (up to 3 % for BGK) are less certain, because the mesh error is up to 0.2 % there.

**Temperature groups**, case hot, cold gas and hot gas each in their own group. Rms error in %, density / temperature of the whole gas:

| Kn | triangles | groups | ES-BGK without groups | groups, mesh error |
|---|---|---|---|---|
| 10 | 2688 | 0.010 / 0.016 | 0.25 / 0.37 | 0.0005 / 0.005 |
| 1 | 2688 | 0.054 / 0.084 | 1.3 / 1.9 | 0.0005 / 0.006 |
| 0.4 | 672 | 0.064 / 0.090 | not run | 0.003 / 0.031 |
| 0.4 | 2688 | did not settle | not run | did not settle |
| 0.2 and 0.1 | 672 | did not settle | 1.1 / 1.7 (Kn 0.1) | 0.016 / 0.050 (Kn 0.2), did not settle at 0.1 |

- About 20 times better than the best model without groups. The hot gas on its own is less accurate: density 2 % (Kn 10) to 9 % (Kn 1) rms per triangle, relative to the
  local hot density, which is nearly zero in much of the room.
- "Did not settle": the rounds between hot and cold group do not converge. The solver reports this itself, it does not return a wrong answer. It also happens with the model's own
  source, so the Boltzmann source is not the cause. Each Kn was started from the one before. **This is the main thing to improve that came out of this work.**

## What this does not show
- Real D2 molecules do not collide as Maxwell molecules. The size of the model error for D2 can differ.
- f* is smooth. Real gas behind an opening arrives from half of the directions only, with sharp shadow edges. That is not tested; there the solver needs more directions.
- The beam and the hot gas are drifting Maxwellians. With one Maxwellian per group the hot case suits the groups model, so its result there is favourable.
- Large pressure ratios, pumps and gates are not in these cases. The literature benchmarks remain necessary.

## Method details
- Default behaviour of the solver is unchanged: 44 result arrays bit-identical before and after adding the source.
- The source is integrated with the element functions. Pautz warns that point values change the observed order.
- The test is sensitive: a collision rate wrong by 1 % is noticed, and two mistakes in my own test code showed up as errors that did not converge.
- Code: `collisions/manufactured.py`; new optional argument `imposed` in `collisions/dvm.py`, `groups.py`; tests: `tests/test_manufactured.py`.
- Scripts: `docs/research/reference_checks/manufactured_*.py`. Data: `/scratch/leuven/380/vsc38070/claude_keep/manufactured/` (not backed up). `groups_boltzmann.jsonl` there is
  invalid (error in the test code, fixed); use `groups_boltzmann2.jsonl`.

## Sources
1. Pautz 2001, LA-UR-01-1487, https://www.osti.gov/servlets/purl/775968 (read). Cites Salari & Knupp 2000 for the method (not read).
2. Rossmanith & Sar, arXiv 2509.21832 (read: the manufactured solutions, eq. 75 and 215).
3. Gamba, Haack, Hauck & Hu, arXiv 1610.00397 (read: eq. 4.4 and 4.5, the solution of Bobylev and Krook & Wu).
4. From memory, not read: Mott-Smith 1951 (shock), Bobylev's Fourier form of the integral. Both were checked numerically.
