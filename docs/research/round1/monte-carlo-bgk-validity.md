# Monte Carlo as a fast model, and is BGK good enough? (round 1)

Status: finished for round 1 (2026-12-24). Labels: [read] = read in the paper itself, [abstract], [snippet], [memory], [mine] = my own estimate.
Rarefaction parameter: delta = p L / (mu v0), v0 = sqrt(2kT/m). With the viscosity-based mean free path delta = 0.886 / Kn, so on the
45 mm gap Kn 10, 1, 0.1 is about delta 0.09, 0.9, 9. The model comparisons below use delta.

**Short answer.**
1. Monte Carlo does not give the fast model. Coupling it to GSIS pays little at Kn 0.1 and above for slow flow; the large gains start near 0.01. Low-noise versions pay when the gas is close
   to one known equilibrium, and a sub-divertor with half-absorbing gates and a pump is not. DSMC is useful as a reference.
2. BGK matched to viscosity is good to about 2-4 % for isothermal pressure-driven flow, also for D2. It is not good for heat: at equal
   viscosity it carries 10 % (delta 1) to 26 % (delta 10) too little heat. The Shakhov model repairs most of that for little extra work.

## 1. The methods in plain words

**DSMC.** Particles fly, then random pairs in a cell collide. Solves the Boltzmann equation. Cells and time step must stay below about 1/3 of the
mean free path and mean collision time (Luo & Wu 2024, introduction [read]).

**Low-variance / deviational Monte Carlo.** Only the difference from a known Maxwellian is simulated, with positive and negative particles:
f = F + f_d (Hadjiconstantinou 2009, eq. 7-9 [read]). For BGK: delete particles with probability dt/tau, create new ones from
(f_loc - F) dt/tau. Variant with weights that stay positive (control variate): VRBGK in PICLas (Teichroeb 2026, eq. 1-3 [read]).

**GSIS + Monte Carlo.** Fluid equations with stress = Newton + correction and heat flux = Fourier + correction. The corrections are measured from the
particles, the fluid equations are solved to steady state, and the particles are shifted and rescaled to the result.
- With LVDSMC for linear BGK, every step (Luo, Li & Wu 2023 [read]).
- With DSMC, "direct intermittent" (DIG): 50 DSMC steps, one fluid solve, repeat (Luo & Wu 2024, section 3 and appendix [read]).

**EIRENE.** Linear Monte Carlo: test particles collide with an artificial Maxwellian background taken from the previous iteration
(Kotov, app. A.3 [read]). Self collisions: n, u, T of the gas itself (eq. 2.6), rate = kT/mu(T) (eq. 2.22 and 2.36), mu ~ T^0.75 (eq. 2.35).

**Kinetic models.** All relax to a target at a rate set by p/mu. BGK: target is a Maxwellian, Prandtl number 1.
Shakhov (S): Maxwellian times [1 + (2m / 15 n (kT)^2) q.V (mV^2/2kT - 5/2)] (Sharipov & Seleznev 1998, eq. 2.49 [read]), Prandtl 2/3.
Ellipsoidal (ES): anisotropic Gaussian (eq. 2.50), Prandtl free.

## 2. Is BGK good enough? The numbers

### 2a. Isothermal pressure-driven flow: yes
Flow rate G, diffuse walls. BGK: Sharipov & Seleznev Tables 3 and 7. Boltzmann: Wu 2017 Tables 1 and 3 (their M times 2; I checked that the
free-molecular tube limit 1.504 agrees). Percentages are mine, both sources [read]. D2 (viscosity index 0.73) lies between the two gases.

| delta | channel BGK | hard sphere | Maxwell mol. | BGK error | tube BGK | hard sphere | Maxwell mol. | BGK error |
|---|---|---|---|---|---|---|---|---|
| 0.1 | 2.031 | 1.956 | 1.852 | +4 / +10 % | 1.404 | 1.398 | 1.386 | +0.4 / +1.3 % |
| 0.5 | 1.602 | 1.564 | 1.534 | +2 / +4 % | | | | |
| 1 | 1.539 | 1.506 | 1.502 | +2 / +2 % | 1.459 | 1.446 | 1.464 | +0.9 / -0.3 % |
| 5 | 1.988 | 1.942 | 1.984 | +2 / 0 % | 2.358 | 2.300 | 2.358 | +2.5 / 0 % |
| 10 | 2.764 | 2.704 | 2.766 | +2 / 0 % | 3.582 | 3.494 | 3.572 | +2.5 / +0.3 % |

- The large error at delta 0.1 belongs to the infinite channel (molecules flying along it for ever); the tube does not show it. [mine]
- Sharipov & Seleznev, section 2.5.4 [read]: "any isothermal gas flow can be successfully calculated with the help of the BGK model".
  Section 6 repeats it: "valid for both monatomic and polyatomic gases".
- Slit, small pressure drop, BGK against S: -1.6 % at delta 1, -0.7 % at delta 10 (their Table 26 [read]).
- Orifice, small pressure drop, W = flow / free-molecular flow. BGK and DSMC: Pantazis & Valougeorgis 2011 Table 2 [read].
  Experiment: Borisov, W = 1 + 0.342 delta, gases including H2 (Sharipov & Seleznev eq. 4.13 [read]).

| delta | BGK linear | BGK nonlinear (p ratio 0.9) | DSMC (p ratio 0.9) | experiment |
|---|---|---|---|---|
| 0.1 | 1.04 | 1.05 | 1.03 | 1.03 |
| 1 | 1.37 | 1.40 | 1.30 | 1.34 |
| 10 | 4.35 | 4.32 | 4.02 | 4.42 |

  Linear BGK is within 2 % of the experiment, DSMC is up to 9 % below it. The authors blame DSMC noise and its small domain for the 7-8 % gap with BGK.
- Rotation: "the Poiseuille mass transfer coefficient is not affected by the internal degrees of freedom" (Tantos 2022, abstract [read],
  Rykov model, rectangular channels).
- Large pressure ratio (more like our gates and pump): Misdanitis 2012 reports "very good agreement" of nonlinear BGK with DSMC for slit and
  orifice [abstract, no numbers]. Graur 2012 and Aristov 2014 made the same kind of comparison; numbers not seen. On the list for the user.

### 2b. Heat and temperature-driven flow: no
| Quantity | delta 0.1 | delta 1 | delta 10 | Source |
|---|---|---|---|---|
| Thermal creep flow, channel, BGK vs Boltzmann | -13 % | -24 % | -26 % | S&S Table 11 [read]; text: "reaches 30 %" |
| Same, Shakhov vs Boltzmann | -8 % | -6 % | +10 % | same table; text: "about 8 %" |
| Heat flux along channel, BGK vs Boltzmann | -1 % | -21 % | -33 % | S&S Table 18, columns b and e [read] |
| Heat flux between plates, BGK vs Shakhov | -1.4 % | -9.6 % | -26 % | [mine], small linear solver, equal viscosity |
| Heat flux between plates, Shakhov / ES vs DSMC | few % | < 5 % / < 3 % | few % | Ambrus 2020, section 5 [read], He |
| Cross effect (heat flux along the flow), S / ES vs DSMC | 20 / 35 % | 10 / 15 % | about 20 % | Ambrus 2020, conclusion [read] |

- In a closed 2D cavity with temperature differences (Kn 0.5) Shakhov and ES give good temperature, but the wrong pattern of the weak thermal
  flow. A velocity-dependent collision rate repairs it (Yuan & Wu 2022, section 6.3 [read]).
- Rotation matters for heat: real N2 carries 26-44 % more heat along a channel than the monatomic model (Tantos 2022, section 4.1 [read]).
- **Sign of the error, two sources disagree.** Kotov (p. 33) says matched BGK conductivity is "overestimated (by 50 %)". Kukushkin 2004 (IAEA IT/P3-24)
  says it is "underestimated". Kotov's own result, lambda = 5 k^2 T n / (2 m nu) = 2.5 k mu / m, is below the monatomic value 3.75 k mu / m, so
  underestimated, to 2/3 of the true value, is right. [mine; Kotov inverts the Prandtl number]
- EIRENE molecules carry only translational heat in this model, so for real D2 the shortfall is larger still: about half. [mine, from memory values]

### 2c. The user's hypothesis (diffuse walls + BGK matched to viscosity is good enough)
- **True for the isothermal case** (gas and walls all 300 K), at 2-4 %. This covers the present reference cases once they are set up correctly.
- **The reason is different.** It is not that the walls emit Maxwellians. It is that without temperature differences there is no heat flux, so the wrong
  Prandtl number has nothing to act on. The slit/orifice flow hardly depends on the wall law at all (S&S section 4.3.2 [read]).
- **Not true for hot gas entering, or walls at different temperatures,** once Kn on the gap is below about 1. And that is the real case: the DSMC
  study of the JT-60SA sub-divertor (section 4) has gas entering at 1118-1336 K with 293 K walls and Kn below 0.5.
- What the heat error does to the pump flux and gate pressure of a sub-divertor: **I found nobody who tested this.**

### 2d. What is published on BGK in EIRENE
- Kotov (thesis = the SOLPS4.2 report, chapter 2 [read]): BGK is "strictly valid only for isothermal flow" (p. 33). ITER divertor Kn is given as 0.1-10.
  Rates against handbook data: up to 26 % off for viscosity, 20 % for diffusion; a factor 2.2 at 2 eV (section 2.4).
- Tests of the implementation, by May 1997: only two, temperature equilibration of two gases and Couette flow (Kotov app. A.3, p. 125 [read]).
- An ellipsoidal version was on the to-do list (Kotov p. 116 [read]). A 2024 EUROfusion talk mentions a BGK-ES option [snippet, server did not answer].
- Moscheni 2026 (appendix on limits of the numerical evidence [read]): the BGK treatment in EIRENE and DEGAS2 "introduces a model error that is
  presently not quantified".
- Varoutis 2025 (W7-X, introduction [read]) uses DSMC because classical BGK is "typically applied only for isothermal and pressure-driven flows".
- **The one direct EIRENE-DSMC comparison** is by Varoutis et al. (JET sub-divertor and gas flow between parallel plates; preprint WPJET1-PR(16)14196,
  probably Fus. Eng. Des. 121 (2017) 13). I could not open it. A search result says EIRENE is 5 % lower "in one regime" [snippet, do not use].

### 2e. The collision rate matters more than the model [mine]
EIRENE's 0.1 eV floor gives 1.4 times the rate at 300 K. With Borisov's orifice formula that raises the flow by 1 % (delta 0.1), 10 % (delta 1) and
31 % (delta 10), against 2 % for BGK instead of Boltzmann. For a comparison with EIRENE use EIRENE's rate; for the real machine do not.

## 3. The 11 questions
1. **Equation.** DSMC and DIG: Boltzmann. LVDSMC in the version used with GSIS: linearised BGK. VRBGK: BGK, S or ES. EIRENE: BGK by iteration.
2. **Tested.** GSIS-LVDSMC: channel, square duct, plates, Kn 0.01-10. DIG: cavity Kn 0.1 to 5e-4, cylinder at Mach 5, Kn 0.1 and 0.01; mixtures too.
   VRBGK: Couette, cavity (Kn 0.1), one closed microtube with 300-350 K. Only DSMC was used in a real sub-divertor.
3. **Error.** GSIS-LVDSMC 0.1-3 % against a deterministic solver (Tables 1-3). VRBGK 0.2 % against BGK in the cavity, 1.8 % against Sharipov in the tube.
4. **Cost as Kn drops.** See the table below. Plain iteration (as in EIRENE) removes a fraction Kn^2/2 of the error per step, so steps grow as 1/Kn^2
   (Luo & Wu 2024, section 2 [read]). For delta 500 on a coarse grid: 126,914 steps against 18 with GSIS, and the plain answer was also wrong.
5. **Mesh.** DSMC and LVDSMC: cells below about 1/3 mean free path. DIG: cells may be larger, the time step may not (Luo & Wu 2024, conclusion).
   No velocity grid, which is the real strength of particles.
6. **Absorbing walls, pumps.** Shown for DSMC: sticking probability in dsmcFoam, checked in Gleason-Gonzalez 5.1.1 (up to 15 % off below 0.02, at most
   10 % elsewhere). DIG and GSIS-LVDSMC papers: walls and far-field inlets only, no absorbing wall. VRBGK: open reservoirs.
7. **Several species.** DSMC yes. DIG yes, two monatomic gases (arXiv 2508.17598). VRBGK: not yet (listed as future work). EIRENE yes.
8. **Noise.** Section 5.
9. **Code.** Open: SPARTA, dsmcFoam, PICLas (with VRBGK). DIG and GSIS-LVDSMC: "in-house"; I found no public code.
10. **What goes wrong, by the authors.** DIG: fluid solve too often = noise makes it unstable; too seldom = no gain (2508.17598, section 3). VRBGK: weights
    drift, "stability remains a concern". LVDSMC: still noisy where the velocity is small.
11. **Section 4 requirements.** (1) two-way gates: yes, natural for particles. (2) conservation: DSMC yes; DIG correction conserves by design; EIRENE's
    iterated BGK only when converged [mine]. (3) species: yes. (4) smooth response: **no**, noise; nobody in these papers looked at gradients.
    (5) restart: yes. (6) collisions off = view factor model: only within noise.

Cost, core time, transient + sampling where split:

| Case | Kn 1 | Kn 0.1 | Kn 0.01 | Source |
|---|---|---|---|---|
| Cavity, DSMC | 0.29 h | 0.35 h | 97 h | Luo 2024a Table 2, Luo & Wu 2024 Table 2 |
| Cavity, DIG | - | 0.41 h | 18 h | Luo & Wu 2024 Table 2 |
| Square duct, LVDSMC (linear BGK) | 900 s | 2000 s | 108 h, still 42 % wrong | Luo 2023 Table 2 |
| Square duct, GSIS-LVDSMC | 1000 s | 1700 s | 2 h | Luo 2023 Table 2 |

So for these slow flows GSIS gives Monte Carlo **almost no gain** at Kn 0.1 and above; the large factors start at 0.01. Exceptions at Kn 0.1: heat between
plates 1536 s to 240 s (Luo 2023 Table 3), and fast flow of mixtures with mass ratio 10-100, 3-9 times (2508.17598 Tables 1-2). On the full 0.6 m our Kn is 13 times lower than on the gap,
so "gap Kn 0.1" is "device Kn 0.008": the slow start-up does count there, the sampling cost stays. [mine]

## 4. The most relevant study: DSMC of the JT-60SA sub-divertor
Gleason-Gonzalez, KIT dissertation 2022, section 5.1 [read]. D2, VHS molecules (viscosity index 0.73), rotation, 2D, the same 45 mm gap as length for Kn.
- Case II, scenario 2: gate 1 at 1.24 Pa, 1119 K, 314 m/s; gate 2 at 4.4 Pa, 1336 K, 589 m/s; walls 293 K, pump absorbs 3 %; Kn < 0.5 everywhere (Fig. 5.25).
  Table 5.3 gives other numbers for the same case (gate 2: 2002.5 K, gate 1: 1.2 Pa), so ask the author before using it as a check.
- With collisions the pressure is 20-40 % higher than without: 30 % below the dome, 25 % in the middle, 40 % at the pump (Fig. 5.26).
- The temperature differs by 3-46 %, most at the gates (Fig. 5.27-5.28).
- Consequences [mine]: (a) stretching the free-molecular model to this case costs 20-40 % in pressure. (b) The gas really is hot at the gates.
- No comparison with EIRENE or BGK is made there. The collisionless check against NEUT2D was only partly successful (30-33 % in density).

## 5. Noise and cost for our case
- Hadjiconstantinou 2003, eq. for E_u and E_rho [read]: relative error in density 1/sqrt(M N), in speed 1/(sqrt(M N) Ma sqrt(gamma)).
  M N = independent particles per cell. It depends on the Mach number, not on Kn. Lower Kn costs more through smaller cells and slower start-up.
- [mine] 0.03 % in density (what EIRENE reaches without collisions) needs 1.1e7 independent particles per cell; 1 % needs 1e4.
- [mine] DSMC at gap Kn 0.1: cells of 1.3 mm, about 1.2e5 cells if the area is 0.2 m^2 (assumed). At the speed of the cavity runs above (8e9 particle
  steps per core-hour), 0.1 % in density costs roughly 150 core-hours if one step in ten is independent. EIRENE now: 26 core-hours, 0.03 %, no collisions.
- Low-noise methods: relative noise no longer depends on the signal size (Hadjiconstantinou 2009, Fig. 3), with "significant savings" expected for relative
  deviations below about 0.1. In the PICLas cavity (10 m/s) the gain was a factor 10.
- **Why this helps little here.** The spread in density between gates and pump is not small. In the PICLas microtube, with only 300-350 K and the matching
  density change, a single global reference gave "nearly equal variance in the pressure" as the plain method; a reference per cell was needed.
- Practical 3D example: W7-X with DSMC, 1-3e8 particles, scatter < 5 %, 6144 CPUs for 48-72 h (Varoutis 2025, section 3 [read]).

## 6. Test cases with numbers
- Channel, tube, square duct, Boltzmann, delta 0.01-100: Wu 2017 (arXiv 1612.04488) Tables 1-3. BGK: Sharipov & Seleznev Tables 3 (channel), 7 (tube).
- Slit, linear, BGK and S: Sharipov & Seleznev Table 26 (delta 0.01-40). **Best first 2D check for a view factor code.**
- Channel of finite length, BGK: Sharipov & Seleznev Table 34. Free-molecular transmission of channels: Table 29.
- Orifice: Pantazis & Valougeorgis Table 2. Thermal creep and heat flux: Sharipov & Seleznev Tables 11, 13, 14, 18, 19.
- Heat transfer between plates [mine], q / q_free-molecular, BGK then S: delta 0.1: 0.935, 0.949; 1: 0.641, 0.709; 10: 0.176, 0.239.
- JT-60SA in DSMC: section 4 above (figures only, no tables).

## 7. What it would take on top of the 2D view factor model
- Monte Carlo: a new particle code, or SPARTA / PICLas next to the model. It reuses nothing of the view factors. Days for a SPARTA case, as a reference. [mine]
- Shakhov instead of BGK in a deterministic solver: one more moment (heat flux, two components in 2D) in the source term, same rays or grid. [mine]
  With the Prandtl number as an input, Pr = 1 gives BGK (to compare with EIRENE) and Pr = 2/3 the better physics (general form: Jaiswal 2019, S-model eq.).

## 8. Papers
**Read (main parts):** Sharipov & Seleznev 1998, J. Phys. Chem. Ref. Data 27, 657 (NIST, open); Kotov, solps-iter/doc/Kotov_SOLPS42_Report.pdf, ch. 2, A.3;
Gleason-Gonzalez 2022, KIT 1000152187, section 5.1; Luo & Wu 2024, arXiv 2407.06818; Luo, Li & Wu 2023, arXiv 2209.07733; Hadjiconstantinou 2009, arXiv
0905.2218; Hadjiconstantinou 2003, arXiv cond-mat/0207430; Teichroeb 2026, arXiv 2606.25813; Ambrus 2020, arXiv 1909.11552; Pantazis & Valougeorgis 2011 (Brunel).
**Read in part (tables, sections named above):** Luo 2024a, arXiv 2406.16639; DIG mixtures, arXiv 2508.17598; DIG theory, arXiv 2511.19061; Wu 2017, arXiv
1612.04488; Yuan & Wu 2022, arXiv 2201.10140; Jaiswal 2019, arXiv 1905.01385; Tantos 2022 (KIT 1000148600); Moscheni 2026, arXiv 2606.29800; Varoutis 2025 (KIT 1000187840);
Kukushkin 2004, IAEA IT/P3-24.

**Wanted from the user, most important first:**
1. Varoutis et al. 2017, Simulation of neutral gas flow in the JET sub-divertor, Fus. Eng. Des. 121, 13, doi 10.1016/j.fusengdes.2017.05.108, and the
   preprint WPJET1-PR(16)14196 (scipub.euro-fusion.org): the only EIRENE-DSMC comparison found.
2. Misdanitis, Pantazis, Valougeorgis 2012, Pressure driven rarefied gas flow through a slit and an orifice, Vacuum 86, 1701, doi 10.1016/j.vacuum.2012.02.014.
3. Graur, Polikarpov, Sharipov 2012, slit at arbitrary pressure ratio, BGK and S against DSMC, ZAMP, doi 10.1007/s00033-011-0178-4.
4. May 1997, dissertation FZ Juelich (in German): the original BGK tests in EIRENE. Reiter, May et al. 1997, J. Nucl. Mater. 241-243, 342.
5. Aristov, Shakhov, Titarev, Zabelok 2014, Vacuum 103, 5: Boltzmann against S-model, short pipe into vacuum.

## 9. Conclusion for this case
- **Monte Carlo as the fast model: stop** (fairly sure). Reasons from the papers: little gain from GSIS at Kn >= 0.1, noise remains, low-noise gain needs small
  deviations, no DIG or low-noise case with absorbing walls found. What would change my mind: a low-noise method with a local reference shown on a flow with
  a pump and a large density drop.
- **DSMC as an independent reference: keep** (SPARTA, one or two cases). It is the only way to check BGK and EIRENE in this geometry. Costs credits: ask first.
- **Collision model: BGK now, Shakhov as a switch.** Sure for isothermal flow (several independent sources, one experiment). For hot inflow I am sure about the
  heat flux error, not about its effect on pump flux and pressure: nobody published it. A deterministic solver with both models would answer it cheaply.
- Weak points: no numbers seen for large pressure ratios; the EIRENE-DSMC paper is unread; the literature on gradients of Monte Carlo was not searched.
