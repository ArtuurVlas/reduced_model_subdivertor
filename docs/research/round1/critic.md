# Critic of round 1 (2026-12-24)

Labels: **[P]** = I read it in the source text or table. **[A]** = abstract only. **[S]** = search result only. **[C]** = my own calculation
or small script. "I conclude" = my reasoning. delta = p L/(mu v0) = 0.886/Kn, v0 = sqrt(2kT/m). mfp = mean free path.
Scripts: `/tmp/claude-2538070/papers/critic/` (slab.py, extra.py, cav.py; seconds on one core, not kept for ever).
## 0. Verdict
- The numbers I checked were nearly all copied correctly. What goes wrong is the **length used for Kn**, and conclusions carried over from another setting.
- The plan is defensible, but four statements in it are not true as written: "linear for a fixed collision rate", "balance exact by track
  volumes", "approaches the view factor model" and (from the reports) "one cell per mean free path".
- **I found nobody who solved steady BGK gas flow with characteristics plus Krylov, or with Krylov on the moments.** All evidence for GMRES comes from
  linear, one-moment problems. So this is a new combination of known parts and has to be proven step by step.

# Task 1. Claims checked
## 1a. Plain iteration counts
Tables copied correctly [P]: 1906.05280 (14, 14, 99, 1823 at delta 0.1, 1, 10, 100), 2004.10530 (24, 24, 226, 40917 at Kn 10, 1, 0.075, 0.0027),
2411.08575 (68, 189, 743, 2114). Remarks:
- They stop on the change per step (1e-5 or 1e-6), not on the true error, so they are lower bounds.
  2411.08575 is charge exchange with a fixed plasma plus ionisation, not self-collisions; its Kn uses the temperature decay length.
- Extra data nobody used: channel flow, 1612.04488 Table 1: 49 / 777 steps at delta 1 / 10 for hard spheres, tolerance 1e-10 [P].
**Contradiction between reports.** For our lowest case (gap Kn 0.1):
| Report | Says | Length used |
|---|---|---|
| ugks | about 100 iterations, "acceleration is welcome but not essential" | 45 mm gap |
| gsis | 1000 to several thousand | 0.6 m |
| characteristics | thousands | mean chord 0.17 m |
| scout | tens of thousands, about 100 with GMRES | 0.6 m |

**ugks is wrong here.** Gap Kn 0.1 is delta about 150 on 0.6 m, so its own table points to the 1823 row, not the 99 row. Its time estimate (4-20 minutes) falls
with it. The same slip is in two-simple-models ("the kinetic equation itself is not slow").

My test [C]: 1D slab, linear BGK, density + velocity + temperature, left side half absorbing, right side absorbing 0.3, 1e-4 true error:
| delta | 0.1 | 1 | 3 | 10 | 30 | 100 |
|---|---|---|---|---|---|---|
| plain iteration | 22 | 57 | 135 | 472 | 2143 | 17592 |
| GMRES, no preconditioner | 5 | 8 | 13 | 29 | 65 | 189 |

So the hope in gsis that absorbing gates shorten the iteration is not supported: loss at the edge does not help the middle. The published case it cites
has a sink in the volume (ionisation). At gap Kn 1 and above (delta 15 or less on 0.6 m) plain iteration is still usable: some hundreds of sweeps.

## 1b. "A direct or Krylov solve avoids the slow iteration"
| Evidence | Problem | What it shows |
|---|---|---|
| 2508.11564, 2112.03573 (EPFL) [P] | neutrals, charge exchange, **fixed** rate, density only, volume sink | 10 iterations at N = 5300, one case, **no scan in Kn** |
| 2612.24335 [P] (ugks read it, did not mention this) | same type, 1D, matrix-free GMRES | plain iteration 22 -> 1368 as the scattering ratio goes 0.59 -> 0.99; GMRES count not given |
| 2512.22157 [P] | radiation in equilibrium, one unknown per cell | 927 and 909 GMRES(50) iterations at thickness 100 |
| Takeda, Smith, Kitada, KNS paper [P] | neutrons, 1D **characteristics**, 1200 cells | 628 and 542 GMRES iterations without preconditioner; diffusion preconditioner 589 and 510 and no faster |
| Dahmani et al. 2005, Le Tellier & Hebert 2004 [S] | neutrons, characteristics + GMRES | the combination is established there; diffusion-type preconditioners used |
| Mieussens 2000, 2409.01910 [P, parts] | **BGK gas**, steady, 2D | Jacobi + line Gauss-Seidel; Gauss-Seidel + multigrid. **Not Krylov** |
| 2607.03910 [P] | Boltzmann gas, Newton outside | 2-5 Newton steps for Kn 1 to 0.001; inside it uses plain or fluid-accelerated iteration, not Krylov |

- For **BGK gas flow: no published evidence found**, only the toy tests of scout (density only), characteristics (one shear mode) and mine (three coupled
  moments, 1D). They agree: GMRES grows about linearly with thickness, plain iteration about quadratically.
  "Avoids" is too strong. It is a square root, not a cure: about 200-300 iterations at gap Kn 0.1 [C, extrapolated], and hundreds in published thick cases.

## 1c. Cost claims
**2508.11564 (EPFL).** Table 1 copied correctly [P]: 24.2/6.8 s, 158.5/20.5, 396/33.8, -/92 s. What the reports leave out:
- The gain in the table is at most 11.7x (assembly) and 6x (solve). The paper's "one to two orders of magnitude" is not in its own table.
- Times are for **one** block (gas to gas, density). Each further moment needs its own matrix (the paper says 3 more per plane). A BGK coupling
  needs up to 16 blocks.
- The kernel is point to point, with the singular diagonal patched by a fixed distance (cell diagonal). Nothing makes the cell balance exact, and conservation is
  not discussed. No obstacles, no shadow edges.
- The matrix is rebuilt when the collision rate changes: in our case at every outer step.

**2409.05895 (GSIS, DTT).** Characteristics uses it as strong evidence; gsis calls it not like for like. **gsis is right** [P]:
- The paper compares **no flow result with DSMC**. It shows only grid and velocity independence (240 000 against 360 000 cells).
- The DSMC cost (0.688 million core-hours) is taken from another paper, with 40 million cells and coils and pipes that GSIS leaves out. The authors themselves
  lower the claim from 4 to 3 orders for that.
- "88 steps, 44 core-hours": the sentence follows the Kn 4.26 paragraph (so gsis reads it), but a commented-out table in the LaTeX ties the same numbers
  to Kn 0.0426. Undecided. The Cartesian run at Kn 0.0426 costs 4 to 354 core-hours depending on the velocity grid.
- The Kn range is inconsistent inside the paper: a caption says 0.00426-0.426, its file names 0.0426-4.26. Hence ugks (0.0043-4.3) against gsis (0.043-4.3).
- **Scout is wrong** that absorbing pumps and hot inflow are "both untested" for GSIS: this paper runs 1000 K gas, 300 K walls, pump 0.05-0.3
  (Results section). It is right only for the newer 2610.07658.

## 1d. BGK accuracy, isothermal
Checked against Sharipov & Seleznev 1998 Tables 1-3, 7, 26 and 1612.04488 Table 1 [P]: the numbers in monte-carlo-bgk-validity are right.
- two-simple-models says "within 2 % in the channel". True only from delta 1 up. At delta 0.1: BGK 2.031, Boltzmann 1.85 to 1.96 depending on
  the molecule, so 4 to 10 %. In a tube it is about 1 %.
- "Any isothermal gas flow can be calculated with BGK" is called an **anticipated** recommendation in the source, drawn from flow between two plates (sec. 2.5.4). It is
  an extrapolation for 2D flow with a pump. The best support there is KIT: pumped flux of BGK and DSMC within 1 % in a 2D W7-X shape (slide 10, table checked).
- Heat: thermal creep 0.295 against 0.389 (Boltzmann) at delta 1 [P]. The -24 % is right.

## 1e. Ray effect
- 1909.01535 [P]: decay as exp(-t/tau), hardly visible after 4 tau (time-dependent 1D test). Correct. 1907.07109 [P]: 10 201 Cartesian points show it at Kn 10, 1192 unstructured points do not; 2319 against 189 s. Correct, but judged by eye.
- The slit table in ugks (60 equal angles: -0.27 % at length 5) is that agent's own script, not literature. Plausible; not repeated.
- **"No velocity grid, so no ray effect" belongs only to the integral equation with integrated kernels** (1909.01535 states it for the integro-moment method, citing
  Varoutis 2008; it does not test it). **It does not hold for the plan**, which has a fixed set of directions, nor for the "gather" form.
- Finer cells make it more visible: a cavity at Kn 8 with 40 angles has wavy contours on 60 x 60 cells, and they fade with 80 angles or 30 x 30 cells
  (Ho et al. 2019, Fig. 10 [P]).

## 1f. Other corrections
- **Cell size.** Scout ("about 1 cell per mean free path") and characteristics (0.6 GB "with cells of one free path") are too optimistic, see 2.2.
- S&S Table 34 (finite channel) includes a factor L: at delta 0, G = L W/sqrt(pi) (checked for L = 1, 5, 10 [C]). No report says so.

# Task 2. Attack on the plan
## 2.1 "Linear for a fixed collision rate" is not true
The source is rate x n x Maxwellian(u, T). With the rate fixed it is still nonlinear in u and T. It is linear only if (a) only the density is unknown, or (b) the
Maxwellian is linearised around a reference state. With (b) around 300 K and rest: fine for the present cases (298.5 K), wrong for gas entering at 1000-2000 K, and
emission can become negative. The published way is Newton around the *local* Maxwellian: 2-5 outer steps (2607.03910, closed flows, no pump). **I conclude: plan
Newton-GMRES from the start, with the rate inside the Newton step.** A simple outer loop on the rate has no published convergence record here.
A 1D test cannot settle it: in 1D the rate disappears when the coordinate is measured in free paths.

## 2.2 Flat source: cells must be well below the mean free path
Flat-source characteristics, channel flow [C]; the finest run gives 2.7654 at delta 10 (S&S Table 3: 2.7638):
| cell / mfp | 0.25 | 0.5 | 1 | 2 | 4 |
|---|---|---|---|---|---|
| flow error, delta 10 | -0.6 % | -2.3 % | **-8 %** | -19 % | -34 % |
| flow error, delta 100 | -0.6 % | -2.7 % | **-10 %** | -27 % | -51 % |

- Cause: the flat source adds false viscosity, about as (cell/mfp)^2. Literature agrees: "constant source method behaves very poorly in the diffusion limit" [S];
  characteristic methods split into a class that "fails dramatically" and one that works in thick cells (Adams, Wareing, Walters 1998 [A]).
- For our 0.119 m2 at gap Kn 0.1 (3.5 mm): 1e4 cells at one mfp, **4e4 at half, 1.6e5 at a quarter**. The dense matrix grows from about 0.6 to 9 to 150 GB
  (scaled from characteristics). This decides against the plain dense matrix at Kn 0.1, and in favour of tracks.
- The remedy in neutronics is a linear source per cell [S]. Pure through-flow is forgiving: the pumped fraction in my slab changed by only 0.1 % at one mfp [C]. **So a good
  pumped fraction does not prove that the flow field is right.**

## 2.3 Balance is exact only under conditions
- Segment lengths must be rescaled **per direction** to the true cell area. DRAGON does this with an angle-dependent factor (Wu & Roy, sec. 2.1 [P]). A volume averaged
  over directions balances only an isotropic source, and a moving Maxwellian is not isotropic (I conclude).
- The same is needed for the **walls**: tracks times spacing must give the true projected length per direction, otherwise walls leak.
- The discrete Maxwellian must have exact mass, momentum and energy moments. Plain sampling misses by up to 3.8 % (2612.24335 [P]). If all three hold, momentum and
  energy balance as well; in my slab the total closes to 1e-14 [C].
- The cell-average velocity is **not** the flux: 1-2 % different at one mfp [C]. Take gate and pump flows from the tracks, never from n u.
- **Exact balance is not accuracy.** Two normalisations in DRAGON, both conservative, differ by a systematic 6-10 % in a small difference quantity
  (incremental cross section; Wu & Roy, sec. 4 [P]). Our pumped fraction change is also a small difference.

## 2.4 The collisionless limit is only approximate
- With tracks the limit is the view factor model *with angular error*. Collisions change the pumped fraction by 1 % at Kn 10 (0.3604 -> 0.3643) and presumably less at Kn 30. By the ugks
  table 60 angles cost 0.3-0.7 % in narrow gaps, 120 angles 0.1-0.2 %. So Kn 3-30 is where this plan is weakest, and requirement 6 is not met exactly.
- Published remedy (radiation): wall emission exactly, only the gas part by directions ("modified DOM", 1909.01535 introduction [P]). Not tested for gas flow
  with pumps. Its trap: exact wall part plus discrete gas part no longer balance by themselves, so a normalisation is needed (see 2.3).

## 2.5 Speeds
- Two functions are needed, not one, once T is unknown (energy in the third direction).
- The speed cannot be integrated beforehand on tracks: the averaged attenuation (Abramowitz function) of two segments is not the product of the two. This is the price
  for having no matrix; the integral equation does not pay it.
- Slow molecules see thick cells at any Kn. Gas at 1000-2000 K with 300 K walls needs a speed range 1.8-2.6 times wider. Test before fixing 10-16 speeds.

## 2.6 GMRES
- About 250-300 iterations at gap Kn 0.1, times the outer steps. It stores one vector per iteration (small: 4 numbers per cell). Restarting can stall it.
- Own cost estimate, half-mfp cells, 0.5 mm track spacing, 60 angles, 12 speeds: 2e8 segment updates per sweep, 1-3 s on one core; 1000-3000 sweeps (5-10 outer steps assumed), so
  **about 0.3 to 2.5 core-hours**, against 26 for low-noise EIRENE without collisions. The gain is real but not huge at the dense end; at Kn 1 and above it is minutes.
- A closed box (cavity test) gives a singular system: fix the total mass. Below gap Kn 0.1 a preconditioner is needed; that is the fluid part of GSIS. Known in 2D linear BGK: Lihnaropoulos et al. 2007 (wanted, not read).

## 2.7 Tracks or dense matrix?
| | Tracks + GMRES | Integral equation, dense or compressed |
|---|---|---|
| Collisionless limit | approximate | **exact** |
| Ray effect | yes | **no** |
| Cell balance | **exact with the conditions of 2.3** | only after normalisation |
| Rate changes with density | **just sweep again** | rebuild everything |
| Hot gas, nonlinear | **possible** | kernels derived for the linearised equation |
| Gap Kn 0.1 at half-mfp cells | **fits in memory** | 9 GB or compression, untested with shadows |
| Published for rarefied gas in 2D | not found | yes (Taguchi & Charrier 2008; Varoutis 2008) |

I conclude: tracks for gap Kn 0.1-1, integral equation for Kn 3-30 and as an independent check. The plan's best argument is the density-dependent rate.
The real competitor is KIT's plain DVM (2D, 784 velocities, below 1 % from DSMC). Wrapping GMRES around such a solver tests the main unknown (2.1, 2.6) without tracks.

## 2.8 What should stop the plan (thresholds are my proposal)
1. Newton/GMRES does not converge with density-dependent rate, pump 0.3 and gates 0.5 at gap Kn 1.
2. Cavity numbers (T2) not within 1 % with half-mfp cells and at most 120 angles.
3. Pumped fraction without collisions more than 0.1 % from the view factor model.

# 3. First test cases, numbers copied from the source
**T1. Channel, no collisions** (S&S 1998, Table 29 and eq. 5.8 [P]). Transmission, diffuse walls, L = length/height: 1: 0.6844; 2: 0.5421; 5: 0.3565; 10: 0.2408.
Gives the angular error directly.

**T2. Lid-driven cavity: best first 2D test** (closed, straight walls, no reservoirs, linearised, diffuse, all walls T0). Values by Varoutis, Valougeorgis, Sharipov 2008 as
printed in Rana et al. 2013, Tables 1-2 [P]. delta = p0 L/(mu v0), L = side. D = mean shear stress on the lid / p0; G = integral of |vx|/v_lid over the
vertical line x = 1/2 (their eq. 30; the absolute value is my reading of a garbled PDF text, without it closed-box flow gives 0).
| delta | 10 | 5 | 2 | 1 |
|---|---|---|---|---|
| D | 0.415-0.417 | 0.502-0.507 | 0.580-0.592 | 0.620-0.631 |
| G | 0.143-0.145 | 0.127-0.128 | 0.111-0.112 | 0.104-0.106 |

The printed formula leaves out the lid speed. D must be per unit of v_lid/v0: my free-molecular value in that unit is **0.685** [C], which continues the row. Check in the original paper.
The spread is 0.5-2 % (their two numbers per entry).

**T3. Channel flow, BGK** (S&S Table 3 [P]): G = 2.0314, 1.6017, 1.5389, 1.9883, 2.7638 at delta 0.1, 0.5, 1, 5, 10. Continuum limit delta/6 + 1.016. Tests cell size alone.

**T4. Array of cylinders, periodic, BGK, diffuse** (Taguchi & Charrier 2008, Table I, grid II [P]). k = (sqrt(pi)/2) l0/period, driven by a weak pressure gradient; -M_P = mass flow per unit cell.
| k | 0.1 | 0.5 | 1 | 2 | 5 |
|---|---|---|---|---|---|
| radius 0.25 | 0.4191 | 0.2733 | 0.2661 | 0.2780 | 0.3160 |
| radius 0.30 | 0.2579 | 0.1759 | 0.1735 | 0.1828 | 0.2074 |

Best accuracy (3 digits) and the only one with shadows. Needs periodic tracks and circles cut into straight pieces.

**T5. Flow through a gap: closest to our gates** (S&S, small pressure difference, BGK, diffuse, delta with gap height a [P]).
Slit, Table 26, flow / free-molecular flow: 1.066, 1.244, 1.438, 1.801, 4.556 at delta 0.1, 0.5, 1, 2, 10.
Channel of length 5, Table 34: 1.00, 1.01, 1.10, 1.19, 2.18 at delta 0, 0.1, 1, 2, 10 (includes the factor L, see 1f).
**Trap:** the reservoirs must be about 40 mean free paths wide (S&S sec. 4.1 [P]), so do this after T2.

Not covered by any table I read: absorbing walls together with collisions, a large density drop, hot inflow. For those only EIRENE or DSMC can judge.

# 4. Sources and gaps
Newly read (parts): Takeda, Smith & Kitada, "Research on an efficient preconditioner using GMRES method for the MOC" (kns.org); Ho et al. 2019 (strathprints 66686);
  Mieussens 2000 (LRC 2000/07, Toulouse); Wu & Roy; 2305.11998 (long characteristics + multilevel, radiation).
- Searches for BGK or rarefied gas with GMRES, Krylov, Newton-Krylov or long characteristics (arXiv and web) gave no hit. That is not proof that none exists.
- Wanted: Varoutis et al. 2008, 10.1016/j.jcp.2008.03.008 (T2 definitions, cost against DVM) - **first**; Lihnaropoulos et al. 2007, 10.1080/00411450701468415;
  Adams, Wareing, Walters 1998, Nucl. Sci. Eng. 130 (thick cells); Dahmani et al. 2005, Ann. Nucl. Energy 32, 876 (characteristics + GMRES).
