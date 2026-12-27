# Temperature groups with Shakhov instead of ES-BGK in the cold group (2026-12-27)

A test variant. No default was changed, nothing in `collisions/` was touched, nothing was tuned. Settings were fixed beforehand and are the same for both variants; every case that was run is listed.

**Advice (changed after the review): keep ES-BGK in the cold group as default, Shakhov as an option. Choose one of the two for a whole series, no automatic change inside it.** Shakhov looks slightly better, by 0.1-0.5 points on the pumped fraction, but in a few cases next to a vacuum it finds no solution where ES-BGK does. Where both solve they differ by 0.1-0.7 % (typically 0.3 %), so changing model halfway gives a step of that size; if Shakhov fails, redo the series with ES-BGK.

**After the review** (27 Dec; findings_shakhov.md of the reviewer; not repeated there: channel at T ratio 1.96, heat counted at the gates, published cases):
- Code and the repeated numbers are right; the difference between the variants is the same (0.45 points) on three meshes in the cold case at Kn 1.
- "Nearer in 12 of 14" below is weaker than it looks. Shakhov lowers the pumping in all 11 cases with gas from the gates, and ES-BGK is above the simulation in 10 of them: one common shift, not 12 separate observations. With the known error of the simulation taken off (0.4 / 0.9 / 1.6 % by Kn) Shakhov is nearer in 7 and ES-BGK in 3 (mean error 0.47 against 0.65 %); if the simulation were 1 % low everywhere it would be 4 against 7.
- What stays: with gas set free below the gates Shakhov moves the other way and is nearer whatever that error is. Those are 3 cases of one geometry.

- **For our case (real D2 in the sub-divertor)** its pumped fraction is nearer to the particle simulation in 12 of 14 cases, the same in 1 and worse in 1 (Kn 0.3 with 12 % hot gas, -0.5 instead of -0.3 %). The 11 cases with gas from the gates: mean error 0.8 instead of 1.1 %, largest 1.8 instead of 2.1 %.
  The gain has the right sign on both sides: gas from the gates is pumped a little too much and gas set free below the gates a little too little, and Shakhov makes both smaller (+1.8 to +1.3 %; -1.0 to -0.6 %). So it can not be the known error of the simulation itself, which goes one way only.
- **Published cases:** better for flow driven by pressure or temperature (long channel, channels between reservoirs, box-channel-box, cavities). Worse for the total heat from the hot bottom wall (0.8 to 1.2 points; the profile up the middle of that box is the same or better) and, by 0.1-0.3 points, for the temperature between hot and cold plates.
- **The fear that Shakhov fails with hot gas does not come true inside the groups:** beam of hot gas in cold gas the same as ES-BGK within 0.1 %, at most 0.1 % negative molecules, while as one gas it is clearly the worse one.

## 1. What the variant is, checked in the code

`groups.solve(..., prandtl=2/3, es=False)`; the default is `es=True` (ES-BGK).

- `es` and `prandtl` reach only the solution of **group 0** (gas around the temperature of the coldest wall; everything a wall sends back). With `es=False` its collisions with itself follow Shakhov's model with the density, velocity, temperature and heat flux **of group 0 alone**, not of all the gas. So the variant does what it says.
- What the hot groups bring into group 0 (their products after collisions) is the same in both variants.
- **The hot groups do not change.** Between groups the products go where the Boltzmann equation sends them; within a hot group they are a Gaussian that keeps the right shares of stress and heat flux (Prandtl number 2/3). That does not depend on `es`.
- Without hot gas (nothing above 1.41 times the coldest wall) there is only group 0, and `groups.solve` *is* `dvm.solve` with Shakhov or ES-BGK. For those cases (marked * in the table) the columns of the two one-gas models are used.

## 2. How it was run

- Published cases: both rounds, through `benchmarks.py`, on two meshes. Cross section of the published gas in all groups (`molecules` in `published/common.py`; real D2 would add an error of its own of 0.1-0.4 %).
- Hot walls: for the groups a wall always sends back cold gas, so a hot wall is a row of open gates with an inflow of the wall's temperature. Check with one gas (ES-BGK): the same heat and force as with a real wall (solid hot bar, 1.13199 against 1.13199).
  **Changed after the first results:** heat and force of the hot bar and the hot bottom are now counted from the molecules that pass the gates. At first they were taken from the cells next to the wall, as for the other models. That gave -32 and -26 % for the bar at Kn 0.2 on two meshes; at the gates it is -3.5 %. The groups have a flat source in each cell, so their heat flux *next to a hot wall* is poor on these meshes. For ES-BGK both ways agree (-3.5 at the gates; -4.5, -3.8 % from the cells on two meshes). It hit both variants alike.
- Gas beam box: the reviewer's particle simulation (cold gas at 300 K, a beam of hot *gas* at 8 or 3 times the temperature; Maxwell molecules, statistical error 0.03-0.05 %, cells and steps 0.06-0.15 %), script `gas_beam_box.py`.
- Real D2: the 11 cases of the model comparison, 8 of them with whole fields, and 3 with gas set free below the gates, against our own particle simulation. That simulation pumps 0.4-1.6 % too little because of its cells (`2026-12-25-model-comparison.md`, corrections), so differences below about 0.5 % do not rank anything.

## 3. Both variants side by side

Difference from the reference in %. "rms" is a spread and has no sign. In brackets: change from the coarser to the finer mesh. "nearer": which one is closer to the reference; "same" when they differ by 0.1 or less. * no hot gas, so this is the one-gas model of the cold group.

| Case | quantity | groups, ES-BGK | groups, Shakhov | nearer |
|---|---|---|---|---|
| long channel, delta 1 * | flow | +7.44 (0.35) | +3.18 (0.31) | Shakhov |
| long channel, delta 10 * | flow | +2.57 (0.04) | +1.87 (0.03) | Shakhov |
| slit into vacuum, delta 10 * | - | no solution | no solution | - |
| channel l/h 1 into vacuum, delta 10 * | flow | +4.57 (1.20) | no solution | - |
| channel l/h 10 into vacuum, delta 10 * | flow | +9.62 (0.00) | +8.46 (0.10) | Shakhov |
| channel between reservoirs, T ratio 1.21, Kn 10 * | flow | +0.09 (0.36) | -0.55 (0.36) | ES-BGK |
| channel between reservoirs, T ratio 1.96, Kn 1 | flow | -21.25 (8.93) | -13.77 (8.75) | Shakhov |
| channel between reservoirs, T ratio 0.16, Kn 1 | flow | +15.35 (0.80) | +7.88 (0.81) | Shakhov |
| backward-facing step, Kn 0.01 * | flow | +0.57 (0.00) | +0.45 (0.02) | Shakhov |
|  | T rms | 5.40 (0.99) | 4.69 (0.98) | Shakhov |
| box-channel-box, 600/300 K, Kn 0.2 | speed rms | 10.11 (11.47) | 6.97 (12.10) | not settled |
|  | T rms | 0.20 (0.17) | 0.21 (0.18) | same |
| cavity, smooth lid, delta 0.1 * | vortex | +0.19 (0.30) | +0.14 (0.29) | same |
|  | T rms | 0.29 (0.76) | 0.36 (0.71) | same |
| cavity, smooth lid, delta 1 * | vortex | +1.74 (0.10) | +1.35 (0.07) | Shakhov |
|  | T rms | 1.74 (0.31) | 1.21 (0.39) | Shakhov |
| cavity, smooth lid, delta 10 * | vortex | +2.36 (0.26) | +1.68 (0.28) | Shakhov |
|  | T rms | 2.04 (0.22) | 1.79 (0.12) | Shakhov |
| cavity, smooth lid, delta 1, Mach 1.1 | vortex | +1.69 (0.20) | +1.35 (0.23) | Shakhov |
|  | T rms | 0.74 (0.24) | 0.56 (0.36) | Shakhov |
| cavity, uniform lid, delta 10 * | vortex | +1.27 (0.18) | +1.21 (0.18) | same |
| cavity, uniform lid, delta 50 * | vortex | +0.52 (0.06) | +0.48 (0.06) | same |
| cavity, walls 263-283 K, Kn 1 * | T rms | 0.29 (0.15) | 0.22 (0.19) | same |
|  | q rms | 0.54 (0.21) | 0.25 (0.27) | Shakhov |
|  | u rms | 3.20 (0.10) | 2.45 (0.11) | Shakhov |
| cavity, walls 263-283 K, Kn 0.5 * | T rms | 0.32 (0.08) | 0.28 (0.12) | same |
|  | q rms | 0.77 (0.19) | 0.42 (0.24) | Shakhov |
|  | u rms | 5.66 (0.14) | 3.60 (0.15) | Shakhov |
| cavity, walls 263-283 K, Kn 0.1 * | T rms | 0.59 (0.01) | 0.31 (0.06) | Shakhov |
|  | q rms | 1.42 (0.12) | 1.02 (0.12) | Shakhov |
|  | u rms | 3.48 (0.60) | 1.13 (0.67) | Shakhov |
| cavity, bottom 600 K, rest 300 K, Kn 0.3 | heat | -0.00 (0.04) | +0.95 (0.04) | ES-BGK |
|  | q rms | 0.97 (0.17) | 0.21 (0.17) | Shakhov |
| cavity, bottom 600 K, rest 300 K, Kn 0.13 | heat | +0.70 (0.09) | +1.91 (0.08) | ES-BGK |
|  | q rms | 0.63 (0.16) | 0.48 (0.15) | Shakhov |
| cavity, bottom 600 K, rest 300 K, Kn 0.05 | heat | +1.20 (0.15) | +2.02 (0.13) | ES-BGK |
|  | q rms | 0.30 (0.40) | 0.33 (0.18) | same |
| plates, T ratio 4, Kn 2.5 | heat | +1.60 (0.00) | +1.56 (0.00) | same |
|  | T rms | 1.98 (0.00) | 2.11 (0.00) | ES-BGK |
| plates, T ratio 4, Kn 0.5 | heat | +1.87 (0.04) | +1.98 (0.04) | ES-BGK |
|  | T rms | 2.28 (0.02) | 2.57 (0.02) | ES-BGK |
| plates, T ratio 4, Kn 0.1 | heat | -0.35 (0.29) | +0.32 (0.30) | same |
|  | T rms | 0.46 (0.10) | 0.34 (0.10) | Shakhov |
| plates, T ratio 10, Kn 2.5 | heat | +1.82 (0.00) | +1.80 (0.00) | same |
|  | T rms | 1.23 (0.01) | 1.39 (0.01) | ES-BGK |
| plates, T ratio 10, Kn 0.5 | heat | +3.35 (0.04) | +3.49 (0.04) | ES-BGK |
|  | T rms | 2.08 (0.03) | 2.20 (0.03) | ES-BGK |
| solid hot bar in a cold box, Kn 0.2 | heat | -3.08 (0.45) | -3.02 (0.56) | same |
|  | force | -4.50 (36.14) | -4.64 (36.27) | not settled |
| solid hot bar in a cold box, Kn 1 | heat | -2.71 (0.01) | -1.85 (0.02) | Shakhov |
|  | force | +24.46 (3.98) | +17.71 (3.65) | Shakhov |
| solid hot bar in a cold box, Kn 5 | heat | -1.12 (0.02) | -0.48 (0.02) | Shakhov |
|  | force | +151.39 (3.92) | +89.13 (3.35) | Shakhov |
| hot gas beam (8 x 300 K) into cold gas, Kn 10.0 | n rms | 0.05 (0.00) | 0.05 (0.00) | same |
|  | T rms | 0.09 (0.01) | 0.09 (0.01) | same |
| hot gas beam (8 x 300 K) into cold gas, Kn 1.0 | n rms | 0.38 (0.00) | 0.32 (0.00) | same |
|  | T rms | 0.37 (0.00) | 0.32 (0.00) | same |
| hot gas beam (8 x 300 K) into cold gas, Kn 0.3 | n rms | 1.22 (0.00) | 1.17 (0.00) | same |
|  | T rms | 1.46 (0.01) | 1.39 (0.01) | same |
| hot gas beam (8 x 300 K) into cold gas, Kn 0.1 | n rms | 2.12 (0.06) | 2.11 (0.07) | same |
|  | T rms | 2.77 (0.07) | 2.76 (0.08) | same |
| hot gas beam (3 x 300 K) into cold gas, Kn 1.0 | n rms | 0.18 (0.00) | 0.14 (0.00) | same |
|  | T rms | 0.14 (0.00) | 0.12 (0.00) | same |
| hot gas beam (3 x 300 K) into cold gas, Kn 0.3 | n rms | 0.45 (0.00) | 0.36 (0.00) | same |
|  | T rms | 0.36 (0.00) | 0.34 (0.00) | same |
| shock wave, Mach 2.05 | - | no solution | no solution | - |
| shock wave, Mach 6.5 | - | no solution | no solution | - |
| shock wave, Mach 9 | - | no solution | no solution | - |
| square cylinder at Mach 5, Kn 0.13 | - | no solution | no solution | - |
| D2, hot gas through the gates: step Kn 1, 0.12 of the flux at 20000 K | pumped | 0.1 | 0.0 | same |
|  | mean density | -1.2 | -1.2 | same |
| D2, hot gas through the gates: Kn 1, 0.02 of the flux at 20000 K | pumped | 1.9 | 1.4 | Shakhov |
|  | mean density | 1.0 | 0.7 | Shakhov |
| D2, hot gas through the gates: Kn 3, 0.12 of the flux at 20000 K | pumped | 0.7 | 0.5 | Shakhov |
|  | mean density | 0.1 | -0.0 | same |
| D2, hot gas through the gates: Kn 1, 0.12 of the flux at 20000 K | pumped | 0.8 | 0.5 | Shakhov |
|  | mean density | 0.0 | -0.1 | same |
| D2, hot gas through the gates: Kn 0.3, 0.12 of the flux at 20000 K | pumped | -0.3 | -0.5 | ES-BGK |
|  | mean density | -2.0 | -2.1 | same |
| D2, hot gas through the gates: Kn 1, 0.3 of the flux at 3000 K | pumped | 0.4 | 0.2 | Shakhov |
|  | mean density | -0.6 | -0.6 | same |
| D2, gas set free below the gates: 20000 K | pumped | -1.03 | -0.6 | Shakhov |
| D2, gas set free below the gates: 2900 K | pumped | -1.02 | -0.62 | Shakhov |
| D2, gas set free below the gates: measured JT-60SA inflow | pumped | -1.08 | -0.71 | Shakhov |
| D2, cold gas through the gates (one gas): Kn 3 | pumped | 1.1 | 0.8 | Shakhov |
|  | mean density | 0.7 | 0.5 | Shakhov |
| D2, cold gas through the gates (one gas): Kn 1 | pumped | 1.8 | 1.3 | Shakhov |
|  | mean density | 1.2 | 0.8 | Shakhov |
| D2, cold gas through the gates (one gas): Kn 0.3 | pumped | 1.7 | 1.3 | Shakhov |
|  | mean density | 1.0 | 0.7 | Shakhov |
| D2, cold gas through the gates (one gas): Kn 0.1 | pumped | 2.1 | 1.8 | Shakhov |
|  | mean density | 1.5 | 1.3 | Shakhov |
| D2, cold gas through the gates (one gas): step Kn 0.3 | pumped | 1.0 | 0.8 | Shakhov |
|  | mean density | 0.5 | 0.4 | same |
| D2, whole fields: all cold, Kn 2.5, 10 mm | pumped | 0.9 | 0.6 | Shakhov |
|  | mean density | 0.5 | 0.3 | Shakhov |
|  | density rms | 0.6 | 0.4 | Shakhov |
|  | T rms | 0.2 | 0.2 | same |
| D2, whole fields: all inflow hot, no drift, Kn 2.5, 10 mm | pumped | 0.3 | -0.0 | Shakhov |
|  | mean density | -0.6 | -0.7 | same |
|  | density rms | 0.9 | 0.8 | same |
|  | T rms | 1.0 | 0.9 | same |
| D2, whole fields: all inflow hot and drifting, Kn 2.5, 10 mm | pumped | 0.4 | 0.0 | Shakhov |
|  | mean density | -0.7 | -0.9 | ES-BGK |
|  | density rms | 1.1 | 1.0 | same |
|  | T rms | 1.1 | 1.1 | same |
| D2, whole fields: the same, 15 mm | pumped | 0.8 | 0.3 | Shakhov |
|  | mean density | -0.5 | -0.7 | ES-BGK |
|  | density rms | 1.1 | 0.9 | Shakhov |
|  | T rms | 1.3 | 1.2 | same |
| D2, whole fields: Kn 0.3, 12 % hot | pumped | -0.3 | -0.5 | ES-BGK |
|  | mean density | -1.9 | -2.0 | same |
|  | density rms | 2.1 | 2.1 | same |
|  | T rms | 2.6 | 2.5 | same |
| D2, whole fields: Kn 1, 30 % at 3000 K | pumped | 0.1 | -0.1 | same |
|  | mean density | -0.7 | -0.7 | same |
|  | density rms | 0.9 | 0.8 | same |
|  | T rms | 1.2 | 1.1 | same |
| D2, whole fields: Kn 1, cold | pumped | 1.3 | 0.8 | Shakhov |
|  | mean density | 0.9 | 0.5 | Shakhov |
|  | density rms | 1.0 | 0.6 | Shakhov |
|  | T rms | 0.2 | 0.2 | same |
| D2, whole fields: Kn 1, 12 % hot | pumped | 0.6 | 0.3 | Shakhov |
|  | mean density | 0.0 | -0.1 | same |
|  | density rms | 0.4 | 0.3 | same |
|  | T rms | 1.0 | 0.9 | same |

How often each is nearer: published cases with hot gas: no solution 4, ES-BGK 9, Shakhov 11, not settled 2, same 18. Published without hot gas (one gas): no solution with one or both 2, ES-BGK 1, Shakhov 16, same 6. D2, hot gas through the gates: ES-BGK 1, Shakhov 5, same 6; gas set free below the gates: Shakhov 3; cold gas: Shakhov 9, same 1; whole fields (partly the same cases on finer cells): ES-BGK 3, Shakhov 11, same 18. Rows are not independent, so this is a summary, not a statistic.

- **On a third, finer mesh** (published flow against the two variants): channel between reservoirs, T ratio 1.96: -17.8 and -10.4 %; T ratio 0.16: +14.0 and +6.6 %; box-channel-box, speed: 7.1 (mean -5.4) and 3.0 % (mean -1.5). So Shakhov is clearly nearer there. The groups themselves need fine cells in these cases; one gas gives -16 / -8 % and +13 / +6 % already on a coarse mesh.
- **Force on the solid hot bar:** poor with both (+24 / +18 % at Kn 1, +151 / +89 % at Kn 5; ES-BGK as one gas -40 and -33 %). It is about 3 % of the pressure, a small difference of large numbers. At Kn 0.2 it is not settled with the mesh.
- **Channels into vacuum:** the published curve is doubtful (first round); do not judge by them.

## 4. The gas beam box, all versions (rms of density / temperature in %, 40 x 40 cells)

| Beam, Kn | one gas: ES-BGK | one gas: Shakhov | one hot group: ES-BGK | Shakhov | ratio 2: ES-BGK | Shakhov | ratio 1.41: ES-BGK | Shakhov |
|---|---|---|---|---|---|---|---|---|
| 8 x, Kn 10 | 0.49 / 0.62 | 0.65 / 0.87 | 0.06 / 0.08 | 0.05 / 0.08 | 0.05 / 0.09 | 0.05 / 0.09 | 0.05 / 0.09 | 0.05 / 0.09 |
| 8 x, Kn 1 | 3.18 / 3.86 | 4.09 / 5.59 | 0.60 / 0.58 | 0.55 / 0.59 | 0.38 / 0.37 | 0.32 / 0.32 | 0.24 / 0.18 | 0.19 / 0.17 |
| 8 x, Kn 0.3 | 4.82 / 5.46 | 6.58 / 8.89 | 1.89 / 1.92 | 1.90 / 2.16 | 1.22 / 1.46 | 1.17 / 1.39 | 0.52 / 0.56 | 0.49 / 0.51 |
| 8 x, Kn 0.1 | 3.06 / 2.96 | 5.50 / 7.51 | 2.31 / 2.22 | 2.44 / 2.86 | 2.12 / 2.77 | 2.11 / 2.76 | 0.93 / 1.23 | 0.99 / 1.19 |
| 3 x, Kn 1 | 0.62 / 0.63 | 0.92 / 1.17 | 0.27 / 0.20 | 0.23 / 0.24 | 0.18 / 0.14 | 0.14 / 0.12 | 0.17 / 0.17 | 0.14 / 0.14 |
| 3 x, Kn 0.3 | 0.88 / 0.76 | 1.53 / 1.79 | 0.71 / 0.48 | 0.63 / 0.65 | 0.45 / 0.36 | 0.36 / 0.34 | 0.38 / 0.42 | 0.31 / 0.36 |

- As one gas Shakhov is the worse of the two with hot gas, as expected (up to 1.1 % negative molecules). With groups that is gone: at most 0.02 % negative, and the two variants are the same within 0.1 %.
- What is left at low Kn comes from the width of the groups (ratio 1.41 halves it), not from the model of the cold group.

## 5. Does it find a solution?

| Case | groups, ES-BGK | groups, Shakhov |
|---|---|---|
| Sub-divertor, cold gas or 12 % at 20000 K, density 3.6e19, 3.6e20, 1.8e21 m^-3, pump takes 30 or 100 % (12 cases) | all | all |
| Everything hot and drifting, 3.6e19, pump 30 or 100 % | yes | yes |
| the same, 10 times denser, pump 30 % | only in steps from thinner gas | only in steps |
| the same, 10 times denser, **pump 100 %** | **yes** | **no, also not in steps** |
| the same, 50 times denser, pump 30 % | only in steps | only in steps |
| the same, 50 times denser, pump 100 % | no | no |
| **Channel l/h 1 into vacuum, delta 10** * | **yes** | **no** |
| Slit into vacuum, delta 10, outer room of 30 widths * | no | no |
| Shock waves Mach 2.05, 6.5, 9; square cylinder at Mach 5 | no | no |
| Plates, ratio 4, Kn 0.1, groups 1.41 apart ("do not settle", the stop rule) | no | no |

The sub-divertor rows were added after the comparison above, and the second try in steps after the first had failed. They have no reference (`groups_shakhov.py sturdy`, 30 mm mesh); where both find a solution the pumped fractions differ by at most 0.7 %.
Negative distributions with Shakhov: largest share anywhere 0.1 % of the molecules in a cell (dense gas next to a pump that takes everything), mean below 0.02 %.

## 6. Time

The same within the noise: real D2 with whole fields, 8 cases, 262 s in all with ES-BGK, 236 s with Shakhov.

## 7. Files

`docs/research/reference_checks/`: `groups_shakhov.py` (prints the table; `collect`, `sturdy`), `groups_shakhov.jsonl` (real D2), `groups_shakhov_runs.jsonl` (all other single runs, with failures), `groups_shakhov_sturdy.jsonl`, `gas_beam_box.py`, `published2/hot_walls_groups.py`, `published2/results/overview.jsonl` (published cases).
To run it again: `python3 docs/research/reference_checks/benchmarks.py --models groups "groups Shakhov"`.
