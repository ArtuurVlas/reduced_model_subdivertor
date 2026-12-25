# How many velocity points and temperature groups does our model need? (2026-12-25)

**[M]** measured today with our solver or particle simulation, **[P]** read in the full text of the source (a part of it, or through a reading tool that quotes it), **[A]** abstract only, **[S]** search result only,
**[N]** from our earlier notes, **[E]** own estimate. Not reviewed. No solver file was changed.

## Answer
**There are three resolutions, and only one of them limits the accuracy.**

| | What it is | Now | Verdict [M] |
|---|---|---|---|
| Directions D | in how many directions, over half a turn, molecules may fly | 24 (default in the code 48) | 24 is ample (0.07 %). 12 gives 0.1-0.15 %, in very thin gas (Kn 30) 0.55 % |
| Speeds S, S_hot | how many speeds per direction | 12-28 | **too many.** 8 gives under 0.01 % in most cases and 0.07 % in the worst. Going from 12 to 40 changes nothing |
| Temperature groups | in how many separate gases, each a factor `ratio` hotter than the last, the gas is split | ratio 2 | **the only one that matters: 0.1-0.7 % error at ratio 2**, 0.4-2.3 % at ratio 4 |

1. **An optimum exists, and ratio 2 is close to it.** The model itself is about 1 % off. Ratio 2 stays just below that; ratio 1.41 costs 3-4 times more and mostly improves digits that the model does not have.
2. **Fewer speeds save little: 15-20 % of the time.** Fewer directions save more: 24 to 12 about 25-30 %. All together, on the hot cases, **about 2 times faster** (37 to 18 s, 23 to 13 s) with 0.1 % change.
   So the number of points is not the key to a fast hot case. The number of rounds between the groups is.
3. **Is the user's view right, that groups are the key with hot gas or hot walls?**
   - **Hot gas coming in: yes.** Error of the pumped fraction with all inflow hot: +2.6 % with one gas, +0.5 % with groups; density with 6 hot cases 3.1 against 0.8 % [N]. But it is the *temperature groups*, not more speeds or directions. They are physics: a hot molecule that hits a cold one must not heat all the gas around it.
   - **Hot walls: no, not up to 1200 K.** One gas for everything is then as good as with cold walls (pumped +0.7 % against +1.4 %, particle simulation as judge), and giving the wall gas its own group
     changed the pumped fraction by 0.1 % for 17 times the time. With hot walls **and** hot inflow the groups are needed again, but for the inflow. At 2400 K the density starts to suffer (3 % rms).
4. **The rule we advise** (nothing fitted): speeds from an error check of the grid itself; directions 24, checked once per geometry; ratio 2, with a second cheap run at ratio 4 that *measures* the error of the groups, and can also correct for it.

## 1. What the literature does
### a. Directions and speeds
| Source | Choice | Read |
|---|---|---|
| Baranger, Claudel, Herouard, Mieussens, [arXiv 1304.5611](https://arxiv.org/abs/1304.5611) | Range: flow velocity +- c sqrt(RT), c = 3-4, over the whole domain. Step: at most a x the **smallest** sqrt(RT); a at most 1 advised, 2 used in the tests. So the hottest gas sets the range and the coldest gas the step | [P] |
| Brull, Mieussens, [arXiv 1304.1776](https://arxiv.org/abs/1304.1776) | The same rule per place in space (c = 4). 30 points instead of 600 or 2551; but 100-400 points at Kn 1 and above, where the distribution has jumps | [P] |
| **Ho et al. 2019**, [Computers and Fluids](https://strathprints.strath.ac.uk/66686/) | **The same grid as ours** (Gauss points in speed, even spacing in angle). Error under 10 % everywhere on the centre line of a cavity needs **4 speeds x 24 / 40 / 48 directions over the full turn at Kn 0.1 / 1 / 8**; reference 8 x 80 | [P] |
| Gauss-Jacobi points, [arXiv 2510.19624](https://arxiv.org/abs/2510.19624) | Also polar: 4 x 4, 8 x 45, 8 x 90, 8 x 120 at Kn 0.001, 0.1, 1, 10. Square grids in the same cases: 8 x 8 to 201 x 201 | [P] |
| Wang et al., [arXiv 1612.06590](https://arxiv.org/abs/1612.06590) | Square grids: 100 x 100 at Kn 1-10, 28 x 28 at 0.1, 8 x 8 near fluid | [P] |
| Su et al. (GSIS), [arXiv 1906.05280](https://arxiv.org/abs/1906.05280) | Points crowded near zero speed at high Kn; 6-8 Gauss points per direction in dense gas | [P] |
| Zhu, Zhong, Xu, [arXiv 1909.01535](https://arxiv.org/abs/1909.01535) | "Ray effect": too few directions give false stripes. It comes from jumps at walls and corners, so it is a matter of **angle**, and it is worst without collisions. An optimal grid "is problem dependent" | [P] |

- The sources agree: the thinner the gas, the more **directions**; the number of speeds hardly changes. A polar grid needs far fewer points than a square one. We already have that.
- Most papers say only that "independence was checked". None gives a formula for the number of directions. The usual proof is a finer run.

### b. Local or adaptive grids
| Source | Criterion | Saving |
|---|---|---|
| 1304.5611 | split a cell of the grid while it is larger than a x the local sqrt(RT) | 7 to 10 x in time in 2D, about 24 x in 3D (their estimate); heat flux within 1-5 % [P] |
| Multi-level grid, [arXiv 2609.35258](https://arxiv.org/abs/2609.35258) | merge points that carry less than 0.25-0.5 % of the mass and energy | 7 to 8 x, within about 2 % [P] |
| Unstructured velocity mesh, [arXiv 1907.07109](https://arxiv.org/abs/1907.07109) | by hand, fine near zero speed | 2.5 to 12 x [P] |
| Xiao et al., [arXiv 1802.04972](https://arxiv.org/abs/1802.04972) | no grid at all where the gas is nearly fluid | 1.7 to 25 x [P, partly] |
| Chen, Xu, Lee, Cai 2012; Kolobov, Arslanbekov 2012 | tree in velocity space | criterion not seen [S] |

These savings are against even, square grids with thousands of points. We have 48 x 12 = 576 Gauss points. **Our temperature groups already are a local grid**: every group has its own range.
A grid that changes from place to place needs interpolation and a repair of the conservation laws, for a part (the speeds) that costs us almost nothing. Not worth building.

### c. Groups in energy
- **Neutrons:** groups are even in the logarithm of the energy (lethargy). Standard sets have steps of one, a half or a quarter: a factor 2.7, 1.65 or 1.28 per group
  ([NJOY manual, ENDF-324 vol. III](https://www.nndc.bnl.gov/endfdocs/ENDF-324-Vol3.pdf) [P]: 30 groups of one lethargy at low energy "for survey calculations"; 68 groups of a quarter for thermal reactors).
  Our ratio 2 is 0.69, ratio 1.41 is 0.35. So we are in the usual range. A collision with an equal mass costs on average one unit of lethargy (textbook result for hydrogen; true for D2 with D2 too) [E]: a step well below 1 is natural.
- **Number of groups:** by comparing with a much finer set, or by an optimiser that removes limits one by one ([arXiv 2605.27895](https://arxiv.org/abs/2605.27895) [P, partly]). That fits a set to a problem, which we do not want.
- **Warning** ([arXiv 2208.09412](https://arxiv.org/abs/2208.09412) [P]): the error "is not necessarily monotonic in the number of groups", because errors cancel. Judge the density too, not only the pumped fraction.
- **Electrons** (Drumm, Kensek, [OSTI 1420736](https://www.osti.gov/servlets/purl/1420736) [P]): logarithmic steps give a clearly smaller error than even ones; error falls with about the power 1.3 of the step.
- **Convergence proof** for neutrons: error at most proportional to the change of the cross section inside a group ([INIS 1980](https://inis.iaea.org/records/8kep5-te643) [A]).
- **Neutral atoms in plasmas** were also done with groups in energy: PLASMX, at most 22 groups ([RSICC](https://rsicc-docs.ornl.gov/abstract/P/PLASMX--00.html) [S]). No paper found that splits one molecular gas in hot and cold groups and tests how many are needed.

### d. Choosing the resolution automatically
- **Check the grid on what is known:** the moments of the Maxwellians that occur must come out right. Same idea as the discrete Maxwellian of Mieussens 2000 [S; also described in 1304.5611]. This is the basis of our rule for the speeds.
- **Goal-oriented error estimates** exist (Abdelmalik, van Brummelen, [arXiv 1708.04131](https://arxiv.org/abs/1708.04131) [A]: 1D, refines where it matters for the heat flux). They need a second, adjoint solution. Too heavy here.
- **Compare two resolutions** and extrapolate (Richardson): the standard way in all fields. Used below for the groups.

## 2. Measurements
JT-60SA sub-divertor, 15 mm mesh, one core. One setting changed at a time, usual setting D 24, S 12-16, S_hot 16, ratio 2, tolerance 1e-5. Error in % against the finest run.
Times are for one core with other work on the machine: good to about 20 %. All times are from before the convergence fix of groups.py (14:47 today), except in the table marked **after the fix**; the answers did not change (1e-5). Cases: 300 K at Kn 1 and 0.1; Kn 1 with 12 % of the flux at 20 000 K ("12 % hot"); all inflow at 1000-1500 K with drift ("all hot", n 3.6e19); walls of 812 K; only the dome at 1200 K.

**Directions** (against 96, hot cases against 48): error of pumped fraction / rms of the density
| D | 300 K, Kn 30 | 300 K, Kn 1 | Kn 0.1 | walls 812 K, Kn 2.5 | dome 1200 K, Kn 0.5 | 12 % hot | all hot | time, all hot |
|---|---|---|---|---|---|---|---|---|
| 12 | **+0.55 / 1.3** | -0.10 / 0.15 | -0.09 / 0.08 | +0.04 / 0.47 | -0.15 / 0.13 | -0.07 / 0.13 | -0.10 / 0.15 | 21 s |
| 16 | -0.05 / 0.53 | 0.00 / 0.08 | +0.01 / 0.04 | -0.02 / 0.22 | -0.01 / 0.05 | -0.02 / 0.07 | -0.01 / 0.08 | 26 s |
| **24** | -0.07 / 0.18 | -0.02 / 0.03 | -0.01 / 0.02 | -0.02 / 0.07 | -0.02 / 0.03 | -0.04 / 0.03 | -0.02 / 0.03 | 34 s |
| 32 | +0.02 / 0.06 | +0.04 / 0.02 | +0.04 / 0.01 | +0.03 / 0.03 | +0.03 / 0.02 | +0.02 / 0.01 | +0.01 / 0.01 | 41 s |
| 48 | +0.01 / 0.01 | +0.01 / 0.01 | +0.01 / 0.01 | +0.01 / 0.01 | +0.01 / 0.01 | reference | reference | 56 s |

Step geometry: D 12 gives -0.09 / 0.06 (Kn 1) and -0.13 / 0.39 (Kn 30). As in the literature, thin gas needs more directions. The density error falls steadily with D; the pumped fraction jumps around, so look at the density.

**Speeds** (against 28-40): error of the pumped fraction
| S | 300 K, Kn 1 and 0.1 | walls 812 K | dome 1200 K | 12 % hot | all hot | S_hot, 12 % hot | S_hot, all hot |
|---|---|---|---|---|---|---|---|
| 6 | 0.000 | -0.02 | **+1.3** | not run | not run | -0.003 | -0.05 |
| 8 | 0.000 | 0.000 | -0.07 | 0.000 | 0.000 | 0.000 | +0.003 |
| 10 | 0.000 | 0.000 | +0.003 | 0.000 | 0.000 | not run | not run |
| 12 and more | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |

- Why so few are enough: the points are Gauss points made for a Maxwellian. The jumps of the distribution are in angle, not in speed. With one temperature even 6 is exact to 5 digits.
- **What asks for more speeds is the spread in temperature** (hottest over coldest gas on one grid), not hot gas as such. The dome case has a spread of 4.
- That can be computed beforehand, without a run. Largest error of the moments (density to energy flux) of any Maxwellian between coldest and hottest:

| Spread | 6 speeds | 8 | 10 | 12 | 16 | 20 |
|---|---|---|---|---|---|---|
| 1.5 | 4e-5 | 2e-7 | | | | |
| 2 | 3e-4 | 1e-5 | 4e-7 | | | |
| 3 | 3e-3 | 4e-4 | 3e-5 | 1e-6 | | |
| 4 (and a hot group at ratio 2) | 2e-2 | 1e-3 | 1e-4 | 1e-5 | | |
| 8 | 9e-2 | 3e-2 | 7e-3 | 2e-3 | 4e-5 | |
| 10 (from 8 on: the stretched grid of dvm.speeds) | | 6e-2 | 2e-2 | 3e-3 | 1e-4 | 2e-6 |
| 67 (20 000 K in 300 K, one grid) | | 2e-1 | 7e-2 | 2e-2 | 2e-3 | 1e-4 |

  It predicts the runs, on the safe side: dome with 6 / 8 / 10 speeds 2 / 0.1 / 0.01 % predicted, 1.3 / 0.07 / 0.003 % found in the pumped fraction.
- **Undersized now, in one place only:** 12 speeds just below a spread of 8 (error of the grid 0.2 %). Everywhere else we use more than needed.

**Temperature groups** (all with D 24): pumped fraction, error in %, and rms of the density in %
| ratio | 12 % hot | all hot | 812 K walls + 12 % hot | step geometry, 12 % hot | time (same order) |
|---|---|---|---|---|---|
| 1.26 | stopped after 15 min | 0.4680 (reference) | - | - | - / 204 s |
| 1.41 | 0.2463 (reference) | +0.02 / 0.29 | 0.3550 (reference) | 0.2646 (reference) | 85 / 94 / 35 / 55 s |
| **2** | -0.12 / 0.29 | **+0.66 / 0.98** | -0.04 / 0.10 | -0.19 / 0.86 | 22 / 33 / 13 / 15 s |
| 3 | -0.41 / 0.84 | +1.8 / 2.1 | - | -0.6 / 2.2 | 15 / 29 / - / 10 s |
| 4 | -0.82 / 1.4 | +2.3 / 2.5 | -0.36 / 0.59 | -1.2 / 3.7 | 13 / 13 / 9 / 6 s |

- The error falls roughly with the square of ln(ratio). Then (ratio 2 minus ratio 4) / 3 is an estimate of the error at ratio 2:
  | | 12 % hot | all hot | hot walls + 12 % | step |
  |---|---|---|---|---|
  | estimated error, pumped | -0.23 % | +0.55 % | -0.11 % | -0.35 % |
  | found against the finest | -0.12 % | +0.66 % | -0.04 % | -0.19 % |
  | left after correcting with it | +0.12 % | +0.10 % | +0.07 % | +0.16 % |
  | density rms, before / after | 0.29 / 0.09 | 0.98 / 0.74 | 0.10 / 0.06 | 0.86 / 0.17 |

  (The finest runs of three of the four are themselves only ratio 1.41, so "left" includes their own error.) The cost is that of the ratio 4 run, 40-70 % extra, instead of 3-4 times.
- **Closer to the converged model is not always closer to reality.** Particle simulation: 0.4687 for all hot (ratio 2 +0.5, corrected 0.0 %); 0.2440 for 12 % hot (+0.8, corrected +1.0 %); 0.2637 for step (+0.2, corrected +0.5 %).
  What is left is the cold gas model (ES-BGK pumps about 1 % too much), not the groups.

**Where the time goes, all hot:** 31 s with D 24, S_hot 16: hot sweeps 11, sweeps of group 0 10, helper fluid equations 6, collisions between groups 3. With D 12, S_hot 8: 3 / 5 / 6 / 3 of 18 s.
With 9 groups (12 % hot) the collisions between groups are the largest part, 6 of 13 s. The two hottest groups held no molecules (less than one in a million) in both cases, and are still computed.
Tolerance 1e-3 instead of 1e-5: 15-25 % faster, change at most 0.02 %.

**Times after the fix**, run together in processor seconds, ratio 2 unless given; in brackets the pumped fraction
| Setting | all hot | 12 % hot | hot walls + 12 % | step, 12 % |
|---|---|---|---|---|
| now: D 24, S 16, S_hot 16, tol 1e-5 | 37 (0.4711) | 23 (0.2460) | 14 (0.3549) | 14 (0.2641) |
| S 10, S_hot 8 | 30 (0.4711) | 19 (0.2460) | 11 (0.3549) | 12 (0.2641) |
| and tol 1e-4 | 26 (0.4712) | 17 (0.2460) | 10 (0.3549) | 9 (0.2641) |
| **and D 12** | **18 (0.4708)** | **13 (0.2459)** | **8 (0.3547)** | **7 (0.2639)** |
| the same with ratio 4 | 6 (0.4786) | 6 (0.2441) | 4 (0.3536) | 3 (0.2612) |
| now, but ratio 1.41 | 77 (0.4681) | 79 (0.2463) | 35 (0.3550) | 54 (0.2646) |
| **D 12 row, corrected with its ratio 4 run** (sum of both times) | **24 (0.4682)** | **19 (0.2465)** | **12 (0.3551)** | **10 (0.2649)** |

The last row lies within 0.1 % of the ratio 1.41 row in all four cases, for a fifth to a third of its time.

**Checked again by the main session** (after the fix, own script, processor seconds; now against D 12, S 10, S_hot 8, tol 1e-4): all hot 0.4711 in 38 s, 0.4708 in 19 s; 12 % hot at Kn 1 0.2460 in 24 s, 0.2459 in 14 s;
12 % hot at **Kn 0.3** (not in the scans above) 0.2704 in 79 s, 0.2701 in 49 s. So 1.6-2 times faster and at most 0.12 % change.
Scripts and results: `/scratch/leuven/380/vsc38070/claude_keep/vgroups/`; the simulation with hot walls: `reference_checks/hot_molecules/wall_dsmc.py`, `wall_compare.py`.

### A broad range of temperatures at once (main session, 15:10-15:40; asked by the user; not reviewed)
Until here every gate let in one or two temperatures. New cases `broad_*` in `cases.py`: the flux of every gate shared equally by 300, 1000, 3000 and 10 000 K. 15 mm mesh, D 24, S_hot 16, rate of the simulation. Kn of the inflow on 45 mm.
Particle simulation (8-10 mm cells, error 0.02 %), pumped fraction and error of the models:
| | simulation | ratio 1.41 | ratio 2 | ratio 4 | one gas, ES-BGK |
|---|---|---|---|---|---|
| Kn 1 | 0.2721 | -0.6 % | -0.9 % | -2.8 % | **+7.6 %** |
| Kn 0.3 | 0.3360 | -1.0 % | **-1.7 %** | -3.6 % | +6.7 % |

So with a broad range the groups **do** limit the accuracy (ratio 1.41 is better in both cases), and "about 1 %, whatever the groups" above is too kind. (r2 - r4)/3 predicts the step from 2 to 1.41 well: +0.6 / +0.65 % against +0.3 / +0.66 %.

Difference with ratio 2 against collisionality: pumped / rms density in %, time of the run
| Kn | ratio 4 | ratio 8 | one gas | time ratio 2 / 4 / 8 / one gas |
|---|---|---|---|---|
| 30 | -0.05 / 0.04 | -0.26 / 0.20 | +0.8 / 0.4 | 4 / 3 / 3 / 2 s |
| 10 | -0.19 / 0.15 | -0.73 / 0.60 | +2.1 / 1.1 | 5 / 3 / 4 / 2 s |
| 3 | -0.70 / 0.69 | -2.0 / 2.0 | +5.2 / 3.1 | 9 / 7 / 6 / 3 s |
| 1 | -1.9 / 2.1 | -3.1 / 4.2 | +8.6 / 6.0 | 26 / 16 / 13 / 3 s |
| 0.3 | -2.0 / 2.9 | +0.4 / 2.1 | +8.5 / 7.7 | 69 / 28 / 19 / 3 s |
| 0.1 | 0.0 / not compared | +2.0 / not compared | +6.1 / not compared | about 91 (D 12, S_hot 8, 45 rounds) / 34 / 21 / 8 s |

- In thin gas the error of coarse groups falls in proportion to 1/Kn: the user's idea (fewer groups when less collisional) is right. But thin cases take 4-9 s anyway. The time is in the dense cases.
- At Kn 0.3 the pumped fraction of ratio 8 is right by chance (density 2.1 % off): a rule must look at the density too.
- Kn alone is no good rule: the spread in the inflow and the share of hot gas count as well.

**Bug found and corrected** (groups.py): Anderson was meant to start when the fractions change by less than 0.01 per round, but the variable tested was the one of the inner loop, so it could start early.
Broad case at Kn 0.1, ratio 2: balance 1.11 with a warning (hidden by `python -W ignore`) before, 0.9999 after (45 rounds). At Kn 0.3 the answer is the same. All 88 collision and coupling tests pass; none of them would have caught it (box geometry does not show it, the real case takes 50-90 s).
Still open: with a coarse mesh and tolerance (20-30 mm, 1e-3) this case stalls with the balance 0.3-0.6 % off. Three other ways to start Anderson were not better.
Scripts and results: `/scratch/leuven/380/vsc38070/claude_keep/vgroups/broad/`.

### What to use for which error [M, combinations marked + were run together]
| Numerical error wanted | No hot gas | With hot gas |
|---|---|---|
| 1 % | D 12, S 8 (Kn above 10: D 16) | ratio 2, D 12, S 10, S_hot 8, tol 1e-4 **+**: 0.4708 (+0.6 %) in 18 s; 0.2459 (-0.15 %) in 13 s. Ratio 4 fails in "all hot" (2.3 %) |
| 0.3 % | the same | the same with the ratio 4 correction **+** (3-6 s more): within 0.1 % of ratio 1.41 in four cases for the pumped fraction; the density can keep 0.7 % |
| 0.1 % | D 24, S 8-10 | ratio 1.41 with D 24 (35-79 s) comes near it; not proven, because only "all hot" has a finer run |

Without hot gas a run takes 1-2 s, of which the start of the program's tables is a good part. There is nothing to gain there.

### Hot walls
Particle simulations made for this (changed copy of hot_dsmc.py: every panel its own temperature; same cross section in the models, `rate=self_rate`; 8-10 mm cells, statistical error 0.03 %). Gates send back half.
Error of the pumped fraction / rms of the density, in %. "One gas" is what the code does now with 300 K inflow, whatever the walls.

| Case | BGK, one gas | Shakhov, one gas | **ES-BGK, one gas** | ES-BGK, wall gas in its own group (test version, 15 mm) |
|---|---|---|---|---|
| all surfaces 300 K, Kn 0.5 (to compare with) | +0.7 / 0.8 | +1.0 / 0.7 | **+1.4 / 1.0** | the same |
| all walls 812 K, Kn 0.5 | -1.0 / 1.2 | +0.4 / 0.6 | **+1.0 / 0.6** | no solution (nearly no 300 K gas left in places) |
| all walls 812 K, Kn 2.5 | -1.2 / 1.3 | -0.1 / 0.6 | **+0.5 / 0.3** | not run |
| only the dome, 1200 K, Kn 0.5 | -1.2 / 5.7 | +0.3 / 1.2 | **+0.7 / 1.1** | +0.7 / 1.2 |
| only the dome, 2400 K, Kn 0.5 | -2.8 / 10 | -0.7 / 3.4 | **+0.1 / 2.9** | -0.3 / 2.0 |

| Hot inflow as well | BGK, one gas | ES-BGK, one gas | **groups as now** (ratio 2 / 1.41) | wall gas in its own group (ratio 2 / 1.41) |
|---|---|---|---|---|
| walls 812 K + 12 % at 20 000 K, Kn 1 | +0.4 / 4.5 | +2.2 / 2.1 | **+0.5 / 0.2**; +0.5 / 0.2 | not run |
| dome 1200 K + all inflow hot | +2.0 / 5.1 | +1.8 / 1.3 | **+1.0 / 1.4**; +0.7 / 1.4 | +0.3 / 1.4; -0.5 / 1.5 |

- **Up to 1200 K, wall gas in group 0 is right**, at least within what the model can do. The error is no larger than with cold walls.
- Why hot walls are milder than hot inflow: every molecule in the room hits the walls many times, so the hot gas is a large, slow part of the whole gas and one temperature describes a place fairly well.
  With hot inflow a few very fast molecules cross cold gas. That is where one common temperature fails [E].
- The model matters more than the grid here: **BGK (EIRENE's kind of collisions, here with the rate of real D2) is 5.7 % off in density with one hot wall**, ES-BGK 1.1 %. This is the known heat conduction fault of BGK.
- Wall gas in its own group costs 2-25 times more and is not clearly better: it moves the pumped fraction by 0.1 % (dome 1200 K, only cold inflow), 0.4 % (2400 K) and 0.7-1.2 % (with hot inflow), to the right value at ratio 2
  and past it at 1.41. That test version is rough: at ratio 1.41 it loses 0.1-0.3 % of the particles, so read its last digits with care.
- The limit is not sharp. At 2400 K (a factor 8 above the coldest wall) the density is 3 % off and the wall group brings it to 2 %. No target or wall of ours is planned that hot [E].

## 3. Recommendation
**Rule**
1. **Speeds:** spread = hottest / coldest temperature that one grid must carry (walls, gates, inflow with its drift energy; for a hot group: 2 x ratio, because its grid reaches twice as high as its range). Take the smallest S whose moment error, computed as in the table above, is below 1e-3.
   Gives 4-6 at one temperature, 8 for a spread up to 4, 14-16 at 8, 20 for 20 000 K on one grid (collisions as in EIRENE). Costs microseconds. Never below 8, as a margin for drift [E].
2. **Directions:** 24. Once per new geometry, and when Kn is above 10: compare with 48 on one cold case (2 s). Density rms above 0.3 %: use 32. No formula from the literature beats that test.
   The code's default of 48 can go to 24.
3. **Groups:** ratio 2. Not wider: the worst error grows to 2 %. Not narrower: the gain is below the error of the model. When the last digits matter: add ratio 4 and report (r2 - r4) / 3 as the error of the groups.
4. **Hot walls:** nothing to change in the groups. Only the speeds must cover the spread in temperature (rule 1). Use ES-BGK, not BGK, when the walls differ in temperature. Tested up to 4 times the coldest wall; at 8 times the density is 3 % off.

**Steps, smallest useful first**
| Step | Change | Expected | Test |
|---|---|---|---|
| 1 | D 24 as default, S and S_hot from the moment check | hot cases 15-20 % faster at the same D, about 2 times against D 48 [M: 56 to 34 s for D alone]; same numbers within 0.05 % | all cases of all_cases.py and all_models_dsmc.py: change below 0.1 % |
| 2 | inside groups.py: tolerance 1e-4 to 1e-3 when 1e-3 is enough; skip groups that hold less than the tolerance | 10-20 % [M] and about 10 % [E] | same, plus the balance of particles and energy |
| 3 | function that also runs ratio 4 and returns the estimate of the error (and the corrected value beside it, never instead of it) | error of the groups known in every hot run, for 40-70 % extra time [M] | the four cases above, then two new ones with ratio 1.41 as referee |
| 4 | D 12 for the first rounds, 24 for the last | 1.5 x [E] | as 1 |
| 5 | fewer rounds between group 0 and the hot groups (now 8-19 rounds, 50-140 passes) | the only place where a factor 3 or more can be found [E]; how is a separate study | - |

Steps 1-4 together: hot cases about 2 times faster [M for the settings, E for the rest]. Accuracy against real D2 stays about 1 %: that is the ES-BGK model of the cold gas, not the resolution.

## Uncertain
- Two geometries only. D 12 was fine in both; a long narrow duct may need more (molecules nearly along the duct). The test in rule 2 is there for that.
- The square law for the groups was seen in four cases, with only 3-5 ratios each. In "all hot" the error is not regular (1.8 % at ratio 3, 2.3 % at 4), and the correction left 0.7 % in the density.
- A cold, fast beam (drift well above the thermal speed) was not tested. Then the check of the speeds and the directions must include the shifted Maxwellian.
- Hot gas in denser gas than Kn 1 (ITER, DEMO) was not measured here; the slab study of 2026-12-24 found narrower groups hardly better there.
- Hot walls: one simulation per case, one geometry, at Kn 0.5-2.5; denser gas not tested. The simulation itself is some tenths of a % low because of its cells (earlier note), the same in all cases.
- Papers not obtained in full: Chen et al. 2012, Kolobov 2012, Naris and Valougeorgis 2005, Mieussens 2000, Stamnes 1991, Till 2015 (thesis on energy elements).

Scripts, not kept in the repository: `/tmp/claude-2538070/s/451458567282/scratchpad/vgroups/` (scan.py, scan_new.py, quad.py, extra.py; hot walls: wall_dsmc.py, cmp.py, coarse.py, groupsw.py; results in out/).

## 4. Built (2026-12-25, after the user's yes; user's idea: let the run decide how many groups it needs)
| What | Where |
|---|---|
| Speeds from a check of the grid: density to energy flux of every Maxwellian that can occur right within 1e-4 (8 at one temperature, 12 for a spread of 4, 20 for 67). 1e-3 was too coarse: the balance was then off by 1e-4 | `dvm.speeds_needed` |
| 24 directions as default, tol 1e-4 in the groups, groups with less than 0.01 tol of the molecules and of the energy are skipped | `dvm.solve`, `groups.solve` |
| Molecules of group 0 that are hit by hot ones and stay in group 0 follow its density **within** a round (sixth part of `partner`). Before, the number of cold molecules crept to its value over 40 rounds in dense gas. If a round fails this way (dense gas, first rounds), it is done in the old way, with the same end result | `groups.solve`, `dvm.solve` |
| Anderson removed: no longer any gain | |
| Restart from an earlier result with everything, also the hot groups: 2 s | `start=` |
| **Number of groups chosen by the run** | `groups.solve_within`, `choose`; default of `model.solve(collisions="real")`, `accuracy=0.02` |

**How the groups are chosen.** Trial solutions on cells twice as large with 12 directions, with ratio 4, 2 and if needed 1.41. From the changes (fractions, each; density, rms) the grid convergence index (Roache 1994, Celik 2008) gives the error of each ratio;
the widest one below `accuracy` is used for one run on the full mesh. Nothing is fitted. Why trials: the error of the groups is the same there (changes from ratio 4 to 2, trial / full mesh: Kn 1 1.90 / 1.91 %, 12 % hot 0.71 / 0.71 %, all hot -1.66 / -1.42 %).
Starting a finer run from a coarser one saved nothing, and stopping when ratio 16 and 4 agree is not safe: all hot 0.3 % apart, while ratio 4 is 2 % off.

| Case | chosen | estimated error | trials + run |
|---|---|---|---|
| broad range, Kn 30 / 10 / 3 | 4 / 4 / 4 | 0.15 / 0.4 / 1.7 % | 4+2 / 3+3 / 4+4 s |
| broad range, Kn 1 | 2 | 1.2 % (simulation: total -0.9 %) | 15+12 s |
| broad range, Kn 0.3 | 1.41 | 1.8 % (simulation: total -1.2 %) | 37+153 s |
| broad range, Kn 0.1 | 2, with a warning: the trial with 1.41 fails | 2.5 % | 60+82 s |
| all hot / 12 % hot / hot walls + 12 % | 2 / 2 / 4 | 2.0 / 1.1 / 0.9 % | 6+15 / 6+10 / 5+6 s |

In a coupling loop the choice is made once: `start=` keeps the ratio.

**Same answers:** 11 real D2 cases and 8 cases with the sub-divertor of the EIRENE runs, ratio 2, before and after: fractions within 0.011 %, density within 0.009 %; 187 s to 108 s together; 12 % hot at Kn 0.3 79 to 31 s, at Kn 1 23 to 12 s, 3000 K 25 to 12 s; cases without hot gas 10 % faster.
Scripts and table: `/scratch/leuven/380/vsc38070/claude_keep/auto_groups/`.

**Open:** ratio 4 in dense gas keeps a balance error of 0.1 % (also before). The estimate watches the fractions and the density, not the energy that goes up through the gates. A choice made at the start of a coupling loop is not checked again when the inflow changes a lot.

### After the review (2026-12-25, afternoon; findings_auto.md of the reviewer). This replaces the way of choosing, the table of choices and "Open" above
The solver changes were right. The choice was not safe: the estimate was too low in 3 of 10 new cases, and runs that did not settle were used as answers. Changed:
- **Why narrow groups did not settle:** when two groups have nearly the same local temperature, all products of their collisions jumped together from one group to the next, for ever. Now the products are spread over at least the width
  of one group when they are divided (numerical, vanishes as the ratio goes to 1; number, momentum and energy exact as before). The reviewer's case (900 / 500 / 300 K, ratio 1.41): balance 0.962 after 25 rounds before, 1.0000 after 8 rounds now.
  Ratio 1.19 in warm dense gas still does not settle (not used). **Ratio 1.41 also not always** (850 K at Kn 1; 900/500/300 K with gates that send back at 300 K): then `solve_within` takes ratio 2 and says so.
  A division weighted in both directions (reviewer) settles both, but is less accurate at ratio 4 and in the step geometry: not taken over.
- **Always three trials.** Two can agree because the inflow falls in the same group (700 K). If the second change is larger than the first, a warning says that the estimate is uncertain.
- The energy through the gates counts in the estimate. A run that does not settle, or whose fractions do not add up, is an error; `solve_within` then takes wider groups and says so.
- Inflow is sorted by its temperature with drift (T + m V^2 / 3 k). Chosen again when density, hottest temperature or hot share of the inflow changes by more than a factor 1.5.

Repeated on 15 mm, accuracy 2 %; "found": largest of the fractions and the density rms against ratio 1.41 on the same mesh:
| Case | chosen | estimate | found | trials + run |
|---|---|---|---|---|
| broad range, Kn 30 / 10 / 3 | 4 / 4 / 4 | 0.12 / 0.44 / 1.5 % | 0.09 / 0.26 / 0.90 % | 7 / 8 / 10 s |
| broad range, Kn 1 | 2 | 0.9 % | 0.71 % | 26 s |
| broad range, Kn 0.3 | 1.41 | 1.4 % | (simulation: total -1.2 %) | 230 s |
| all hot | 2 | 1.6 % | 0.65 % | 25 s |
| 12 % hot, Kn 1 | 4 | 1.5 % | 1.39 % | 24 s |
| 1000 K beam (reviewer) | 2 | 0.9 % | 0.54 % | 42 s |
| all 700 K, Kn 0.3 (reviewer) | 2 | 1.7 %, uncertain | 0.49 % | 18 s |
| 900 / 500 / 300 K, Kn 0.5 (reviewer) | 4 | 1.5 %, uncertain | 0.61 % | 13 s |
| all 1100 K, Kn 0.5 (reviewer) | 1.41, with a warning | 2.3 %, uncertain | simulation 0.3139, model 0.3148: +0.3 % (was +2.8 %) | 45 s |

Fixed ratio 2, before this day's work and now: fractions within 0.04 % for 300 K gas with hot gas in it. With mostly warm inflow the gradual division changes more: all hot 0.11 %, all 700 K 0.11 %, all 850 K 0.27 %,
1300 K at one gate 0.42 %, all 1100 K 0.54 %, towards the simulation in the three cases that have one (reviewer).

**Second look of the reviewer:** estimate 1.1-6 times the error found, in all 10 cases with hot gas (6 new); against particle simulations: 1100 K +0.4 %, 850 K +1.7 %, 1300 K at one gate +0.5 %, step geometry with 900 K +0.3 %; the division keeps number, momentum and energy to 1e-15.
Corrected after it: the choice no longer flips around the hot limit when hotter gas is present (mean energy above that of the walls instead of the share of hot gas), is repeated when walls, gates or released gas change, and ratios above 5.8 no longer lose molecules.
**Open:** broad range at Kn 0.1 not repeated; a beam much colder than its drift needs more directions than 16-24 and now gives an error; energy between the groups 0.3 % out of balance with the user's hot inflow 5 times denser (30 mm; 15 mm not looked at); ratio 1.41 as referee has an error of its own.

### Share of hot gas in the inflow (asked by the user; 30 mm mesh, D 12, real D2; rest of the inflow 300 K)
| Hot part of the flux | Kn | one gas off (pumped, against ratio 1.41) | change ratio 4 to 2 / 2 to 1.41 | chosen at 2 % | molecules / energy (n T) in the hot groups |
|---|---|---|---|---|---|
| 0.5 % at 20 000 K | 1 | +0.2 % | 0.06 / 0.01 % | 4 | 0.1 / 0.7 % |
| 2 % at 20 000 K | 1 | +0.7 % | 0.24 / 0.06 % | 4 | 0.5 / 2.7 % |
| 12 % at 20 000 K | 1 | +4.1 % | 1.1 / 0.28 % | 2 | 2.5 / 14 % |
| 50 % at 20 000 K | 1 | +14.9 % | 2.5 / 0.69 % | 2 | 9 / 42 % |
| 12 % at 3000 K | 1 | +2.1 % | 0.36 / 0.16 % | 4 | 2.1 / 5 % |
| 50 % at 3000 K | 1 | +6.8 % | 0.65 / 0.51 % | 4 | 8.5 / 20 % |
| 12 % at 20 000 K | 10 | +0.6 % | 0.01 / 0.00 % | 4 | 0.4 / 10 % |

Idea of the user: refine the groups by the density at each temperature, or by the distribution. Density alone is a poor guide (2.5 % of the molecules, 4 % error); energy is better, but not in thin gas (10 % of the energy at Kn 10, 0.6 % error).
What counts is the energy that a group passes on in collisions, known in every round (`exchange`). At Kn 1 the energy is spread evenly over the groups in between, so uneven groups would save little there; not tested elsewhere. Script: `claude_keep/auto_groups/frac.py`.

### Uneven groups: narrow where much energy is passed on (idea of the user, tested 2026-12-25 on a copy; not built, not reviewed)
Energy that the molecules of a group carry into collisions with other groups, broad range at Kn 0.3, equal groups of 1.41: 357-505 K 25 %, 505-714 K 12 %, 714-1009 K 9 %, then 6.5, 5.4, 3.2, 4.5, 1.8, 0.3, 6.3 %; group 0 25 %.
Rule tried ("equi"): width in ln(T) ~ (energy passed on per ln(T))^(-1/3): every group the same share of an error that goes with the square of its width (equidistribution, de Boor 1973). From one rough run with ratio 2.
Our own numerical limits in it: narrowest 1.41, none wider than 4, each at most 1.5 times as wide as the one below.

Broad range, Kn 0.3, full mesh (15 mm, D 24, tol 1e-4), against equal groups of 1.41 (simulation: pumped 0.3360):
| Groups | number | pumped | fractions / density / energy up | time (rough run included; machine overloaded) |
|---|---|---|---|---|
| equal, 1.41 | 13 | 0.3319 | - | 182 s |
| rule | 10 | 0.3311 | 0.23 / 0.27 / 0.38 % | 104 s |
| 1.41 up to 1000 K, then 2 (by hand) | 9 | 0.3307 | 0.37 / 0.43 / 0.18 % | 77 s |

Coarse mesh (30 mm, D 12), difference in fractions / density: Kn 0.3 equal 2 0.48 / 1.66, rule 0.30 / 0.37, by hand 0.45 / 0.54, reverse (narrow at the hot end) 0.42 / 1.57, **sudden step from 1.41 to 4 6.2 / 7.5 %**. Kn 1: equal 2 0.25 / 0.63, rule 0.06 / 0.06.
12 % hot: 0.12 / 0.29, rule 0.09 / 0.17. All hot: 0.54 / 0.70, rule 0.28 / 0.26. In these three the rule costs about as much as equal 1.41 on the coarse mesh, because of the rough run; full mesh not run.
Narrower than 1.41 at the cold end (1.19) does not settle well. An error estimate for uneven groups does not exist yet: `choose` works with equal ones.
Scripts and results: `/scratch/leuven/380/vsc38070/claude_keep/uneven/`.

### Refined groups built in (2026-12-25, after the user's yes; reviewed)
- `groups.solve(limits=...)`: lower ends of the groups at any temperature. `groups.refined`: the rule above, from the trial with ratio 2. `groups.choose`: only when ratio 1.41 would be needed, a fourth rough trial with refined groups;
  their error is the difference with the trial at 1.41 plus the estimated error of 1.41 itself. Used if that is within the accuracy asked and there are fewer groups; if the run fails: 1.41, then 2, then 4.
- Broad range at Kn 0.3, all trials included: 225 to 154 s; pumped 0.3311 (1.41: 0.3319, simulation 0.3360), estimate 1.8 %, balance 0.9996. In a coupling loop the choice and its trials are made once.
- Box (100 mm mesh), four mixes: refined 0.05-0.2 % from ratio 1.41 with 6 of 8 or 9 of 12 limits, ratio 2 0.8-2.4 % (fractions, energy, density).
- Asked for 1 %: broad range at Kn 1 takes ratio 2 (0.9 %), all hot takes 1.41 (0.87 %; no room left for refined groups).
- **First rounds in dense gas:** a step of the direct form that only just succeeded could end far off, and the run then failed; which way it went depended on rounding. After a failed step the easy form is now kept for two more rounds. Seven variations of the dense hot box settle, in 5-11 s.
- With equal groups the answers are the same as before.

### Third look of the reviewer (2026-12-25, claude_keep/reviewer/findings_auto.md)
No wrong answers; the estimate was safe in all 7 full-mesh cases with refined groups (0.6-2.2 % estimated, at most 0.4 % found against 1.41). What had to change:
- **The gain above does not hold for `model.solve`.** 225 to 154 s was measured with the collision rate of the particle simulation (`self_rate`). With the rate of real D2 (`rate_d2`, a bit denser in collisions) the refined groups are
  estimated at 2.23 %, just above the 2 % asked: ratio 1.41 is taken, 228 s. At the default accuracy refined groups are rarely used; a real gain in one of the reviewer's cases (30 % at 30 000 K).
- **Refined against even groups of the same number** (rough mesh, against ratio 1.26): clearly better in 5 of 11 cases (broad range Kn 0.3: density 0.92 against 1.36 %), a little better in 2, mixed in 2, worse in the 2 thinner ones; always less
  than 0.6 % apart. Most of the gain over ratio 2 comes from having more groups, not from where they are.
- Now only used if they save a quarter of the groups. Walls and gates may change 5 % before the groups are chosen again (they were compared exactly). A failed last option is tried once more without `start`. One limit works.
  One cold gas gives no estimate (nan) instead of 0.
- Open: a very dense mix (box, 3e20 at 300 / 3000 / 20 000 K) ends in an error (clear message, no wrong answer).
