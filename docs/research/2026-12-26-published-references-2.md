# Published reference solutions, second round

> **Corrected after review, 2026-12-27.** The numbers below are the corrected ones; what was wrong before:
> 1. EIRENE's rate was taken as 1.37 times that of D2 everywhere, which is its value at 300 K. The factor falls with temperature (1.12 at 600 K). At the real temperatures of the two cases the heat from the hot bar is 8 to 36 % too low, not 9 to 40 %; the centre line above the hot bottom 21 to 35 %, not 24 to 41 %. New runs, same meshes.
> 2. Section 3 called comparisons within one group of authors "two groups". The plates and the cavity with a hot bottom rest on one group each.
> 3. The temperature groups were run between the plates with the cross section of real D2 instead of that of the reference. Now run with the law of the reference: the heat becomes 0.1 to 0.4 points better at Kn 0.5 and 2.5 and 0.1 worse at Kn 0.1. (The reviewer had estimated 0.4 to 0.9 points worse; why it is the other way round: section 4.3.)
> 4. "groups1.4 finds no solution at Kn 0.1" was wrong: the iteration was stopped too early, with more rounds it settles.
> 5. The "hot beam" is a solid bar, not a gas beam: now "solid hot bar" everywhere.
> 6. `benchmarks.py` showed a case that newly failed, but did not count it. Now it does, with exit code 1.

Follows `2026-12-26-published-references.md` (first round: channels, openings, step, boxes, smooth lid). Here: other groups of authors than Roohi's, whole fields and lines, and hot gas against cold gas.
Scripts, published values and results: `docs/research/reference_checks/published2/` (sources in `references2.toml`). Nothing in `collisions/` was changed or tuned. The settings of a case were fixed before its comparison; where a check was added afterwards, it says so.

Class **A** exact, **B** accurate solution of the same model equation (tests our solver), **C** Boltzmann equation, DSMC or measurement (tests the physics). Everything new here is class C, except the BGK values for the uniform lid.
delta = size x pressure / (viscosity x v0), about 0.89 / Kn. "EIRENE" = BGK with a collision rate that does not depend on temperature, 1.38 times that of real D2 at 300 K, 1.12 times at 600 K: the collisions of the EIRENE runs. In the cases with one temperature the factor is 1.37; for plates, solid hot bar and hot bottom it is the one at the real gas temperature.

## 1. What came out

1. **BGK collisions as in EIRENE carry too little heat, and it is not small.** Heat between a solid hot bar and cold walls comes out 8 to 36 % too low between Kn 5 and 0.2; heat flux above a hot bottom wall (centre line) 21 to 35 % too low between Kn 0.3 and 0.05, the total from that wall 13 to 24 %. Between plates 1 to 26 % too low; at temperature ratio 10 only 1 to 4 %, because there EIRENE's constant rate is too low for hot gas and hides part of the error.
   **Two parts.** About two thirds or more is the Prandtl number of BGK (1 instead of 2/3): with the right viscosity law BGK is still 5 to 25 % (bar), 14 to 25 % (hot bottom, centre line; total 8 to 16 %) and 2 to 23 % (plates) too low. EIRENE's higher collision rate adds 3 to 11, 7 to 11 and 1 to 3 points.
   Seen against five groups of authors, but never all on one case (section 3).
2. **Shakhov and ES-BGK are within 6 % on the heat, mostly within 3 %,** in all these cases, up to a temperature ratio of 10.
3. **Which of the two:** Shakhov is best for two-dimensional fields and for ratios up to 2-4 (heated cavity 0.1-0.8 % on the heat flux, warm cavity 0.2-0.3 % on the temperature); ES-BGK is best for the temperature at ratio 10 (0.7 % against 5 %). In shock waves Shakhov is better. ES-BGK is clearly wrong for the small net force on a hot body (23 to 85 % off), Shakhov 1 to 35 %.
4. **Temperature groups now have published tests** with really hot gas: between plates at ratio 4 and 10 the heat is right within -0.4 to +3.4 % and the temperature within 0.5 to 2.3 %, no better than plain ES-BGK for heat but much better for the stress (section 4.3). For a shock wave the groups find no solution. This is not the use they were made for (a few hot molecules in cold gas); that is tested in `2026-12-27-groups-with-shakhov.md`.
5. **The references themselves are good:** where two groups did the same case they agree within 0.5-0.7 % on temperature, 0.3-1.2 % on heat flux (the hot bar at Kn 0.13: 3 %) and 0.2 % on the density in a shock wave (section 3). Only the cylinder is less certain: 2 % on temperature, 8 % on the stress at its surface.

## 2. The cases

| Case | Source | Kn | Quantities | Accuracy of the source |
|---|---|---|---|---|
| Closed cavity, walls 263 and 283 K, flow driven by temperature only | Su et al. 2020 (Boltzmann, two methods); Jaiswal et al. 2019 (Boltzmann and DSMC) | 0.1, 0.5, 1 | T, heat flux, stress, velocity on 8 lines | 0.5 % stated |
| Closed cavity, uniform lid | Ghiroldi & Gibelli 2014, Frezzotti et al. 2011 (Boltzmann); Varoutis et al. (BGK, class B); Su, Jaiswal (lines at Kn 1) | delta 0.1-50 | flow of the vortex, velocity and T lines | 0.6 % (2014), 2 % (2011) |
| Closed cavity, bottom 600 K, rest 300 K | Rana et al. 2015 (DSMC, one group) | 0.05, 0.13, 0.3 | heat flux along the bottom and the centre line | 0.2 % stated on the total |
| Solid hot bar, 500 K, in a cold box, 300 K (the paper calls it a beam; it is not a gas beam) | Su et al. 2020 (Boltzmann); Zhu & Guo 2019 (DSMC) | 0.13-13 | heat flux and stress along the bar, heat, force | about 1 % (two groups) |
| Plates, temperature ratio 4 and 10 | Hu & Cai 2020 (Boltzmann and DSMC, one group) | 0.1, 0.5, 2.5 | n, T, stress, heat flux over the gap | 0.2-0.6 % on the heat |
| Shock waves Mach 2.05, 6.5, 9 (hot side 2.1 to 26 times hotter) | Hu & Cai; Su et al. (Boltzmann, DSMC); Alsmeyer 1976 (measured) | - | n, T, u, stress, heat flux | 0.2 % on n at Mach 9 (two groups) |
| Square cylinder at Mach 5 | Su et al. 2020; Chen et al. 2017 (DSMC) | 0.13 | n, T, u on the axis, stress on the surface | T 1.7 %, u 0.7 %, n 2.6 %, stress 8 % (two groups) |

All values were read from the drawing commands of vector figures (exact to about 0.1 % of the axis) or from tables. The DSMC of Zhu & Guo and of Chen et al. and the measurement of Alsmeyer were read as drawn by Su et al., not in the original papers.

## 3. How good are the references: independent solutions of the same case

"Two groups" is a real check of the reference; "one group" (two methods of the same authors) is weaker, because they share gas, normalisation and figure.

| Case | Compared | Groups | Difference (rms) |
|---|---|---|---|
| Warm cavity, Kn 1 | Jaiswal against Su, both Boltzmann | two | T 0.50 %, heat flux 0.3 and 1.2 %, shear 2.2 %, velocity 6 and 14 % (it is only 3e-4 of the thermal speed) |
| | Jaiswal's DSMC against Su | two | T 0.67 %, heat flux 0.8 % |
| | two methods of Su | **one** | T 0.04-0.07 %, heat flux 0.05-0.4 %, velocity 0.4-0.9 % |
| Shock wave, Mach 9 | Hu against Su, both Boltzmann | two | density 0.2 % |
| | Hu's DSMC against Hu's Boltzmann | **one** | density 0.4 % |
| | Alsmeyer's measurement | two | density 0.6-0.8 % |
| Solid hot bar, heat | Su's Boltzmann against DSMC of Zhu & Guo | two | 0.909 and 0.881 (Kn 0.13), 2.396 and 2.377 (1.3), 2.974 and 2.973 (13) |
| Square cylinder, Mach 5 | Su's Boltzmann against DSMC of Chen et al. | two | T 1.7 %, velocity 0.7 %, density 2.6 %, stress on the surface 8 % |

| Plates, ratio 4 and 10 | Hu's DSMC against Hu's Boltzmann | **one** | heat 0.2-0.6 % |
| Cavity with a hot bottom | - | **one, DSMC only** | no second solution found |

The heat of the bar at Kn 0.13 is our own integral over points of a figure: the 3 % there is mostly in the corners. It is as much as the difference between Shakhov and the Boltzmann solution at Kn 0.13-0.2, so at that end this case can not tell Shakhov and ES-BGK apart.
**The plates and the cavity with a hot bottom rest on one group each.** That BGK carries too little heat is seen against five groups (Su, Jaiswal, Hu & Cai, Rana, Zhu & Guo), but not all on one case.

## 4. Results

Numbers are for the finest mesh; every case was run on at least three meshes unless noted, and with more directions and speeds. All meshes: `python3 docs/research/reference_checks/published2/summary2.py`.

### 4.1 Warm cavity, 263-283 K (rms in %, 80 x 80 cells)

| Kn | model | T | heat flux x / y | velocity x / y |
|---|---|---|---|---|
| 1 | BGK | 0.9 | 2.9 / 1.6 | 9.4 / 11 |
| | Shakhov | 0.20 | 0.6 / 0.2 | 2.6 / 2.7 |
| | ES-BGK | 0.24 | 1.2 / 0.5 | 3.3 / 4.2 |
| | EIRENE | 1.8 | 4.8 / 2.8 | 18 / 21 |
| 0.5 | BGK | 1.5 | 5.3 / 2.9 | 11 / 14 |
| | Shakhov | 0.29 | 0.8 / 0.4 | 3.8 / 4.4 |
| | ES-BGK | 0.30 | 1.6 / 0.7 | 5.8 / 7.4 |
| | EIRENE | 2.7 | 8.9 / 5.0 | 19 / 25 |
| 0.1 | BGK | 2.5 | 14 / 7.7 | 3.4 / 3.2 |
| | Shakhov | 0.32 | 2.0 / 1.0 | 1.0 / 0.8 |
| | ES-BGK (40 x 40) | 0.59 | 3.0 / 1.4 | 3.5 / 3.1 |
| | EIRENE | 4.0 | 23 / 12 | 4.0 / 3.5 |

ES-BGK at Kn 0.1 on 80 x 80 cells found no solution (Newton's method stops at a residual of 8e-2). More directions change at most the velocity, by 0.4 points.

### 4.2 Uniform lid: Ghiroldi & Gibelli, with the normalisation settled

In the first round this case was left out because the published number G / Ma could not be tied to our units without guessing. It is now derived and checked:

- Definition (Frezzotti, Ghiroldi, Gibelli, arXiv 1005.5405, the equation before their Table 2): G = (1 / delta) x integral of |u_x| over the vertical line through the middle, u in units of sqrt(2 R T0).
- The 2014 paper divides by the Mach number of the lid. In units of the lid speed the value is therefore the table divided by sqrt(5/3) = 1.2910.
- Check on their own data, without our solver: the integral of the profiles in their figure Vx at the four lid speeds, times the unknown factor, must give their table. The factor needed is 1.286, 1.292, 1.292, 1.292: 1.2910 within 0.4 %.

Flow in units of the lid speed (48 x 48 cells):

| delta | published | BGK | Shakhov | ES-BGK | EIRENE |
|---|---|---|---|---|---|
| 0.1 | Varoutis (B), Frezzotti 2011 | -0.1 %, -0.4 % | same | same | +0.2 % |
| 1 | the same | +0.1 %, +0.7 % | same | same | +2.7 % |
| 10 | 0.1434 +-0.6 % (Ghiroldi 2014) | +1.0 % | +1.2 % | +1.2 % | +7 % |
| 50 | 0.1813 +-0.7 % (Ghiroldi 2014) | +0.45 % | +0.46 % | +0.5 % | +2.9 % |

At delta 10 our BGK agrees with the BGK of Varoutis within 0.1 % and with Frezzotti 2011 within 0.2 %; the 2014 value is about 1 % lower than all of these, just outside its own stated error. Lines at Kn 1 and 50 m/s: 0.25-0.8 % of the lid speed from Su, 0.2-0.3 % from Jaiswal, all models the same (EIRENE 0.4-1.0 %). A lid-driven flow at one temperature does not tell the models apart.

### 4.3 Plates, temperature ratio 4 and 10

Heat against DSMC (against the Boltzmann solution of the same group it differs by at most 0.7 points), rms of the temperature.

| ratio, Kn | BGK | Shakhov | ES-BGK | EIRENE | groups |
|---|---|---|---|---|---|
| 4, 0.1 | -22.6 %, T 4.2 | +0.4 %, 0.6 | -0.5 %, 0.5 | -25.6 % | -0.4 %, 0.5 |
| 4, 0.5 | -10.3 %, T 5.9 | +1.2 %, 2.6 | +1.0 %, 0.5 | -12.6 %, 8.8 | +1.9 %, 2.3 |
| 4, 2.5 | -2.7 % | +1.0 %, 2.7 | +1.2 %, 3.0 | -3.8 %, 6.8 | +1.6 %, 2.0 |
| 10, 0.5 | -6.7 %, T 8.5 | +4.9 %, 5.2 | +1.9 %, 0.7 | -3.5 %, 9.6 | +3.4 %, 2.1 |
| 10, 2.5 | -2.0 %, T 6.5 | +2.2 %, 6.0 | +0.9 %, 2.3 | -1.3 %, 6.8 | +1.8 %, 1.2 |

Meshes of 16, 32 and 64 cells, D 96, S 24 and a channel twice as long change this by less than 0.05 points. The normal stress is the weak spot of the relaxation models (10-20 %).

**Groups** (`plates_groups.py`). In the group model whatever a wall sends back is cold gas, so a hot plate cannot be a wall. It is an open gate that takes everything and sends in gas of its own temperature, which is the same in the steady state. Check: with ES-BGK this gives the values of `plates.py` within 0.001 %. The numbers are on 32 cells.

- **Cross section (corrected).** `groups.solve` gives hot gas the cross section of real D2. First we used that, with the cold plate at 100 K (results kept in `plates_groups_d2.jsonl`). The reviewer warned that the collision rate of D2 is 4 to 6.5 % above the law of the reference at 400-1000 K, and estimated that the heat error with the right law would be 0.4 to 0.9 points larger (2.7 and 4.6 % at Kn 0.5).
  That holds for the rate that the cold group uses (`rate_d2`), but not for the hot groups: their table (`collisions/gas.py`) is 1 to 4 % *below* the law. With the law of the reference in all groups (`molecules` in `published/common.py`, test only) the heat is 0.1 to 0.4 points *better* (+1.9 instead of +2.3, +3.4 instead of +3.7 % at Kn 0.5), 0.1 worse at Kn 0.1, and the temperature 0.1 to 0.3 points worse. The conclusion does not change.
- Against ES-BGK, on which the groups are built: the normal stress is two to four times better (4-12 % instead of 10-24 %), the temperature better at Kn 2.5 (2.0 and 1.2 % instead of 3.0 and 2.3), but the heat is 0.4-1.5 points higher at Kn 0.5 and 2.5 and the temperature at Kn 0.5 worse (2.3 and 2.1 % instead of 0.5 and 0.7).
- Narrower groups (a factor 1.41 apart instead of 2, model `groups1.4`, 16 cells) improve the temperature everywhere: 1.6, 1.5 % at ratio 4 and 0.9, 0.6 % at ratio 10 (Kn 0.5, 2.5). The heat at ratio 10, Kn 0.5 goes from +3.3 to +2.3 %, at ratio 4, Kn 0.5 from +1.8 to +2.2 %. So part of the error is the width of the groups, not the physics.
- Mesh: the heat changes by less than 0.05 points from 16 to 32 cells, except at Kn 0.1 (-0.6, -0.4, -0.3 % on 16, 32, 64 cells). There the heat flux is also not the same at every height, which it must be: 4, 2 and 0.6 % spread on 16, 32 and 64 cells, all of it near the hot plate. In dense hot gas the groups need finer cells than ES-BGK (0.04 %).
- `groups1.4` at Kn 0.1 stops with "do not settle". **Corrected:** that is not a limit of the model. The stop rule compares with one lucky small change while the solution still drifts (section 6). The reviewer let it go on: heat +1.1 % (16 cells) and +1.3 % (24), temperature 0.8 and 0.7 %.

### 4.4 Solid hot bar in a cold box

Heat from the bar and force on it, difference from the Boltzmann solution in % (viscosity ~ T^0.81, 8 cells per unit; 4 to 8 cells moves the heat by 0.2-0.8 points, 8 to 16 by 0.1):

| Kn | BGK heat, force x / y | Shakhov | ES-BGK | EIRENE |
|---|---|---|---|---|
| 0.2 | -25, -32 / -22 | -3.4, -11 / -29 | -3.8, -23 / -53 | -36, -40 / -15 |
| 0.5 | -19, -22 / -9 | -2.9, -15 / -34 | -3.5, -34 / -77 | |
| 1 | -14, -13 / -6 | -2.2, -17 / -35 | -3.0, -40 / -85 | -21, -20 / -11 |
| 2 | -9.4, +1 / +3 | -1.5, -15 / -30 | -2.4, -40 / -84 | |
| 5 | -5.0, +26 / +29 | -0.8, -8 / -15 | -1.5, -33 / -76 | -7.9, +44 / +47 |
| 10 | -2.8, +44 / +52 | -0.4, -1 / -2 | -1.0, -27 / -68 | |

The same with viscosity ~ T^0.5 and T^1: heat Shakhov -5.6 to -0.5 %, ES-BGK -5.9 to -1.3 %, BGK -27 to -5 %. The force is only about 3 % of the pressure on the bar, a small difference of large numbers. Heat flux along the surface, more than 0.2 from the corners: Shakhov 1.0, 1.1, 0.7 % at Kn 0.13, 1.3, 13; ES-BGK 1.1, 2.0, 0.8 %; BGK 16, 10, 2 %; EIRENE 23, 16, 3 %. The reviewer's own evaluation (closed loops around the bar) gives -35.4, -20.6, -7.9 % for EIRENE's heat.
The text of the paper gives the two temperatures the other way round than its own figures and the level of its stress; the bar is the hot one. The reviewer confirmed it with the exact limit without collisions: heat 3.052 for a hot bar, 3.60 for a cold one, published 2.974 at Kn 13.

**Groups** (added 2026-12-27, `hot_walls_groups.py`, the surface of the bar as open gates): heat -3.1, -2.7, -1.1 % at Kn 0.2, 1, 5, as ES-BGK. The force is poor: +24 % at Kn 1, +151 % at Kn 5, not settled with the mesh at Kn 0.2.

### 4.5 Cavity with a hot bottom, 600 against 300 K

| Kn | | BGK | Shakhov | ES-BGK | EIRENE |
|---|---|---|---|---|---|
| 0.3 | heat from the bottom | -8.2 % | +1.0 % | -0.6 % | -13 % |
| | heat flux on the centre line, mean (rms) | -14 % (9.2) | -0.1 % (0.1) | -2.3 % (1.6) | -21 % (14) |
| 0.13 | heat from the bottom | -11 % | +2.1 % | +0.6 % | -18 % |
| | centre line | -19 % (12) | +1.2 % (0.8) | -0.9 % (0.6) | -29 % (17) |
| 0.05 | heat from the bottom | -16 % | +2.1 % | +1.2 % | -24 % |
| | centre line | -25 % (14) | +0.7 % (0.4) | -0.2 % (0.2) | -35 % (20) |

20, 40 and 80 cells: the heat moves by 0.2-0.4 points, the centre line by 0.1. The rms is in % of the largest value on the line, the mean in % of the mean. Maxwell molecules, so BGK has a constant rate here; the EIRENE column is that rate times EIRENE's factor over real D2 at the local temperature (1.38 at 300 K, 1.12 at 600 K).
Part of the +2 % for the bottom sits in the corners, where the wall temperature jumps and the published values are averages over cells, smoothed over neighbours. An extra check, **added after seeing the comparison**: over the middle 80 % of the bottom Shakhov is +0.3 % (Kn 0.3) and +1.5 % (0.13), ES-BGK -1.4 % (0.3), BGK -9 and -13 %.

**Groups** (added 2026-12-27, 40 cells): heat from the bottom 0.0, +0.7, +1.2 %, rms on the centre line 1.0, 0.6, 0.3 % at Kn 0.3, 0.13, 0.05: as good as ES-BGK. Heat counted from the molecules that pass the hot wall; the values in the cells next to it are poor (up to 5 % at Kn 0.05 on 20 cells).

### 4.6 Shock waves

rms in % of the jump (stress, heat flux: of the largest value), against the Boltzmann solutions; 90 cells (EIRENE 60).

| Mach (source) | | BGK | Shakhov | ES-BGK | EIRENE |
|---|---|---|---|---|---|
| 2.05 (Su) | n / T / u | 1.7 / 4.1 / 2.3 | 0.26 / 0.45 / 0.34 | 0.8 / 1.7 / 1.2 | 2.9 / 6.0 / 4.0 |
| 6.5 (Hu) | n / T / heat flux / stress | 2.9 / 7.9 / 11 / 8.7 | 1.0 / 3.1 / 6.3 / 4.8 | 2.2 / 6.1 / 11 / 7.3 | 1.4 / 4.4 / 7.9 / 11 |
| 9 (Hu) | the same | 3.1 / 8.7 / 11 / 9.3 | 1.0 / 3.3 / 6.9 / 5.2 | 2.3 / 6.7 / 12 / 8.1 | 2.9 / 5.4 / 11 / 17 |
| 9 (Su) | n / T / u | 2.2 / 7.1 / 3.9 | 0.5 / 1.7 / 1.0 | 1.6 / 4.7 / 2.9 | 1.1 / 4.7 / 1.9 |

At Mach 9 the two sources give different percentages for the same solution of ours because their points lie differently over the wave; the two density curves agree within 0.2 %. Against the measured density Shakhov is at 1.0 % (Mach 2.05) and 3.5 % (Mach 9).
How it is run: our solver has no mirrors, so the shock stands in a wide strip whose sides send in the mixture of upstream and downstream gas that has the density found on the middle line. A strip half or twice as wide, and D 96, change nothing (0.1 points). Two of the 50 runs found no solution: S 72 at Mach 9 (Shakhov) and the strip twice as wide with BGK at Mach 9.

### 4.7 Square cylinder at Mach 5

**We found a solution only with ES-BGK.** With BGK, Shakhov and EIRENE's rate Newton's method stops at 0.93-0.95 of the full speed (Shakhov also at less than half), however small the steps, and also when started from the finished ES-BGK solution at full speed. This is half an hour of trying, not a proof that no solution exists. Groups, with ES-BGK or Shakhov in the cold group, were tried afterwards (6 cells per side): no solution.

ES-BGK on 6, 10 and 14 cells per side of the cylinder: peak temperature 8.755, 8.763, 8.765 (published 8.775); normal stress on the front +0.3, +0.5, +0.5 %; temperature on the axis 3.8, 5.1, 5.6 % rms, velocity 1.5, 2.7, 3.1 %, density 3.2, 3.7, 4.2 %; shear on the side +26, +14, +8 %, normal stress there -9, -7, -6 %.
So the heights are right, but the hot layer in front is a little thinner (T passes 3 at 1.61 from the centre, published 1.64) and the values on the side and the profiles are **not yet settled with the mesh**: read them as +-1 point (axis) and +-5 points (side). The balance is 0.987, 0.999, 0.999. D 96 changes nothing. A flow this fast is far from ours; not taken further.

## 5. One command for all benchmarks

    python3 docs/research/reference_checks/benchmarks.py --jobs 4

runs the published benchmarks of both rounds with all models on a coarse and a fine mesh and prints one table: case, class, accuracy of the reference, difference per model, and in brackets how much the last mesh step still changed. Cells that moved by more than 0.1 since the saved run (`published2/results/overview.jsonl`) are marked "was ...". A run that worked before and now fails, or is missing although it was asked for, is listed and counted, and the exit code is then 1 (otherwise 0). Checked with a run left out, a run made to fail and a run without the Python modules. `--only plates hot` takes some cases, `--models Shakhov` one model, `--save` writes a new file, `--read` prints a saved one.

The saved baseline is of 2026-12-27, 05:10: 45 cases, 350 runs, 63 minutes of one core in all; with the test variant "groups Shakhov" (`--models`, not in the default) 394 runs, 81 minutes. New in it: a beam of hot gas in a box (`gas_beam_box.py`), and the groups for the hot bar, the hot bottom and the channels between reservoirs.
Failed runs in it: the slit into vacuum with EIRENE's rate on the coarse mesh, and the groups in a shock wave (one of the three is kept in the list, so that it shows when this changes). A dot means: not run, because the model is known to find no solution there or because it is the same as another column.
The flow into vacuum through channels (+4 and +8 %) was already doubtful in the first round (the published curve may be the cause); do not judge a model by it.

    python3 docs/research/reference_checks/benchmarks.py --read docs/research/reference_checks/published2/results/overview.jsonl

prints the baseline without running anything.

## 6. What we saw of the solver (nothing was changed)

1. **The accelerator can make Newton's method fail where the plain method works.** Smallest example: the hot-bottom cavity, 40 x 40 cells, BGK, delta 14, density raised in steps: 0.1 works, 0.2 fails with `accelerate=True`; everything works with `accelerate=False`, in 15 s. Also the plates at ratio 4, Kn 0.1. There is no fallback to the plain method.
2. **`speeds_needed` silently leaves out a fast beam** when the caller gives a `T_max` below the temperature the beam would have if all its motion became heat (T + 2/3 U^2): at Mach 6.5 it chose 18 speeds and the mass flow was 7-14 % wrong; with S = 40 it is right. The reviewer found a silent case: a beam of 5 thermal speeds with `T_max=300` gives pumped -21 % and density -87 % without any warning (with T_max 1000-5000 K 0.4-3.7 % off, with a warning). Only when the user gives T_max without S. A warning would do.
3. **No start in a flow that is empty without collisions** (behind the cylinder, next to a vacuum with Shakhov). A slower flow or a thinner gas first helps in part of the cases.
4. `groups.solve` always uses the accelerator and finds no solution for a shock wave ("no start found"): its cold group is nearly empty in the hot gas. Turning the accelerator off, or adding 2-10 % of cold gas, did not help. (Reviewer: all inflow is in groups 1 and 2, so the cold group starts empty. It is an artefact of a case without walls: walls send back cold gas.)
5. **The groups need finer cells than the other models**, because the source of a hot group is flat within a cell (`groups.sweep`), while the others have a linear one. Speed in the box-channel-box: 22, 10, 7 % on three meshes against 6.8, 6.9, 6.9 % for ES-BGK; heat flux near the hot plate at Kn 0.1: section 4.3. At the densities of the production runs (delta up to 6.5) it is harmless: 0.1-0.7 % per halving of the cells (reviewer).
6. **The groups can stop too early.** The stop rule (`groups.py`, line 280) watches only the fractions through the gates and compares with one small change. Reviewer, plates at Kn 0.1: `tol` 1e-3 or 3e-4 stops with 13 % of the gas in the cold group instead of 88 %, heat +0.3 or +3.7 %, no warning; and with `ratio` 1.41 one lucky small change makes the rule believe that it does not settle.
   Not seen in boxes with cold walls (1e-3 and 1e-6 agree within 0.001).
7. dvm results carry no "converged" flag; only a warning tells.

## 7. Papers to fetch, in the order of what they would add

Automated download was refused (MDPI, IOP, UVic, Springer) or there is no free version; not worked around.

1. Tantos et al., Fluids 9 (2024) 78, doi 10.3390/fluids9030078. Free in a browser.
2. Vargas, Tatsios, Valougeorgis, Stefanov, Phys. Fluids 26 (2014) 057101, doi 10.1063/1.4875235: enclosure with walls at different temperature, kinetic models against DSMC.
3. Ohwada, Phys. Fluids A 5 (1993) and Phys. Fluids 8 (1996): shock wave and heat flow between plates for hard spheres, Boltzmann equation, tables. Bibliographic details still to be checked.
4. Zhu & Guo, Computers & Fluids 193 (2019) 103613, doi 10.1016/j.compfluid.2017.09.019: the solid hot bar, DSMC, original data.
5. Rovenskaya et al. 2013, doi 10.1016/j.compfluid.2012.05.007.
6. Graur et al. 2012, doi 10.1007/s00033-011-0178-4.
7. Sazhin 2015, doi 10.1016/j.vacuum.2015.02.016.
8. John, Gu, Emerson, Numer. Heat Transfer B 58 (2010) 287, doi 10.1080/10407790.2010.528737: lid-driven cavity, DSMC.
9. Chen, Zhang, Zhu, Guo, Science Bulletin 62 (2017) 119, doi 10.1016/j.scib.2016.12.010: the cylinder, DSMC.

Not found in either round: measured or DSMC data for **D2 or H2** in a closed two-dimensional case, and hot gas streaming into cold gas in two dimensions between Kn 0.05 and 10 (our hot inflow from the plasma). For the last one there is now an own particle reference: `gas_beam_box.py` (see `2026-12-27-groups-with-shakhov.md`).
