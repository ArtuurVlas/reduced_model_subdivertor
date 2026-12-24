# Scout: what fusion groups did, and what the other paths overlooked (round 1, 2026-12-24)

Labels: **[read]** = I read the passage in the paper, slides or abstract page named. **[abstract]** = only an abstract exists or was
readable. **[snippet]** = search result only. **[memory]**. "I conclude" marks my own reasoning.
Sources are numbered [n], list in section 6. Local copies: `/tmp/claude-2538070/papers/scout/` (not kept for ever).

## 0. The five findings that matter most
1. **JT-60SA has been done with DSMC, with our definition of Kn.** Scenario #2, 45 mm gap as length: Kn < 0.5 in the *whole*
   sub-divertor; collisions raise the pressure 20-40 % [1, sec. 5.1.3]. So for this scenario the free-molecular model is not
   enough, and the transitional regime is the working point, not a corner case.
2. **A deterministic solver for this problem already exists at KIT.** DIVGAS has a discrete velocity (DVM) module, used in 2D for
   W7-X and DEMO on 20 000-30 000 cells and only 28 x 28 velocities. Pumped flux within 1 % of DSMC [2, p. 10; 3, p. 5].
3. **A close relative of the user's idea is in production in a fusion code.** GBS (EPFL) solves neutrals by characteristics: a
   matrix of cell-cell, cell-wall and wall-wall kernels, i.e. view factors with gas in between, solved with GMRES [4, 5]. It
   has charge exchange with a *given* plasma instead of neutral-neutral collisions; that is the missing piece.
4. **The SUSTech group published a GSIS for a divertor in October 2026** [6]. They state that their earlier (density-based) GSIS
   converges poorly in slow internal flow, and fix it with a pressure-based solver. The GSIS path must use this version.
5. **The slow source iteration has a cheap standard remedy: a Krylov solver (GMRES).** In my toy test the iterations grow like
   the optical thickness instead of its square (section 4). Nobody in the brief named it.

---
# Task 1. Fusion groups

## 1.1 KIT: DIVGAS, ITERVAC (the brief says "ITERVC"), ProVac3D
**DIVGAS.** Two modules, DSMC and DVM, "across the entire range of collisionality" [7, abstract]. Used for JET, ITER, JT-60SA, AUG,
DTT, EU-DEMO, W7-X.
- *DSMC cost.* DTT, 3D: 4096 CPUs, about one week per pumping probability, target scatter below an adopted 5 % [8, sec. 3].
  W7-X, 3D: 6144 CPUs, 48-72 h, 2e7 cells, scatter < 5 % [9, sec. 3].
- *DVM, W7-X, 2D* [2, p. 10]: 2e4 cells, 784 velocities, against DSMC with 8e7 particles. Pumped flux at 1e21 /s, open leakages,
  capture 0.1 / 0.3 / 0.5: 6.70e19 / 1.03e20 / 1.15e20 (DVM) and 6.64e19 / 1.02e20 / 1.14e20 (DSMC). Slides name it "transient BGK
  kinetic equation". **It marches in time: 5e5 steps** (DSMC 1e7). No run time given.
- *DVM, DEMO, 2D* [3, p. 3-5, 11]: Shakhov model (right Prandtl number), 30 000 triangles, 28 x 28 velocities, D2 entering at
  **4000 K**, capture 0.02-0.3. Molecule model (hard sphere or other) changes the pumped flux by about 5 %.
- KIT lists as drawbacks of DVM: complex geometry, gas mixtures and polyatomic gas [2, p. 7].
- I conclude: accuracy of a deterministic 2D model is shown. What is missing there is speed: 5e5 time steps is exactly what
  GSIS/Krylov would remove. **I found nobody at KIT using GSIS or another steady-state accelerator.**

**JT-60SA with DSMC** (Gleason-Gonzalez thesis [1], sec. 5.1): 2D cut with two gates, chevron and pump, i.e. our geometry.
- Case II, scenario #2, inflow from SONIC (Table 5.3 and text p. 108): gate 1 at 1.2 Pa and 1119 K, gate 2 at 4.4 Pa; walls 293 K,
  diffuse; pump absorbs 3 %. *The thesis is inconsistent*: gate 2 is 2002 K in Table 5.3 and 1336 K in the text; the caption of
  fig. 5.26 says the pump absorbs 97 %.
- Kn = VHS mean free path / 0.045 m; below 0.5 in the whole domain (p. 109, fig. 5.25).
- Collisions on vs off: pressure +20-40 % (about 30 % under the dome, 25 % region II, 40 % near the pump); temperature differs
  3-46 %, most at the gates (p. 109-112).
- The IAEA abstract of the same work says "more than factor two" for Kn 0.1-1 [10, abstract]. That does not match the 20-40 % in
  the thesis; I could not resolve it (perhaps another quantity or place).
- Earlier check without collisions: DSMC and NEUT2D agreed only partly, NEUT2D gives colder gas, unexplained (p. 112).
- Inlet pressure at the pump is above 1 Pa; nominal 100 m3/s falls to 70 m3/s in free-molecular flow [11, slide].

**ITERVAC** (network of channels). Flow per channel from a 4-parameter fit in Kn, F = c1/Kn + c2 + c3 Kn/(c4 + Kn), fit error < 3 % on
long-tube data [12, eq. 2]. Against DSMC in a 2D ITER sub-divertor: good agreement at 6 of 10 probes, **factor 2 or more at probes 2-5**;
accuracy in the transition regime quoted as 5-20 % for tubes and 8-40 % for orifices [1, sec. 5.2, p. 133-136, eq. 5.4].
I conclude: good for ducts behind the pump, not for the field between the gates.

**ProVac3D**: collisionless test-particle code. 16-40 % pressure difference from collisional codes on JT-60SA [snippet of 13].

## 1.2 Coupling a separate sub-divertor code to an edge code
- **Bonelli et al., JET** [14, read]: SOLPS gives flux through two gaps -> DSMC -> returned flux as albedo per gap -> SOLPS. **Two rounds
  were enough** in all four plasma cases (sec. 5.1, fig. 2).
  - Albedos: 0.88-0.92 (HFS) and 0.84-0.86 (LFS); SOLPS had assumed 0.98 and 0.90 (Table II).
  - Inflow was a Maxwellian at rest at 1180-4364 K (Table 1); the authors say the outcome invalidates that equilibrium assumption.
  - Kn 0.2-4 (length: inlet gap; text says 0.81 m, but the gaps are 0.08 m, so probably 0.081 m).
  - Even a perfect pump removes only 16 % of what enters (sec. 5.1, fig. 4).
- **W7-X**: one-way EMC3-EIRENE -> DIVGAS; the iterative loop is described but left out as too costly [9, sec. 3]. Only 3-4 % of the
  inflow is pumped, the rest leaks back [9, intro]. **Sub-divertor pressure is proportional to the incoming flux** over 1e19-1e24 /s [9].
- I conclude: only flux and albedo per gate were exchanged. Species, speed and direction of the return flux (requirement 1) would
  go beyond what has been published. A slow code limited the loop; a fast one would remove that limit.

## 1.3 EIRENE and neutral-neutral collisions
- ITER, first BGK runs (Kukushkin et al. 2004) [15, sec. 2, read]: molecular pressure under the dome about x2, mainly because D2 is
  heated by hot atoms; atom pressure at the duct falls sharply. They admit BGK gives Pr = 1 instead of 2/3: rates are matched to the
  viscosity, so **heat conduction is underestimated**.
- KIT criticism: classical BGK "typically applied only for isothermal and pressure-driven flows" [9, intro].
- JET, DIVGAS against EIRENE: "EIRENE underestimates ... 5 % as long as the Kn ..." [snippet, 16]; condition cut off, paper wanted.
- JT-60SA with SONIC and new neutral-neutral collisions (Umezaki et al. 2025) [17, sec. 3.1, read]: D2 pressure in the sub-divertor
  +15 %, atom pressure lower, heat load hardly changed. Collision data from Krstic.
- JT-60SA is not extreme: see 1.5.

**On the user's hypothesis (BGK matched to viscosity is good enough).** *For*: DVM-BGK gives the pumped flux of DSMC within 1 % with
gas at 600 K and walls at 303-400 K [2, p. 3, 10]. *Against*: only fluxes, no temperature field, and only a factor 2 in temperature.
Real inflow is 1100-4000 K. For DEMO the same group chose Shakhov, "good choice for coupled flow and heat transfer" [3, p. 4].
I conclude: likely fine for pumped flux, unproven for temperature near hot gates. Shakhov costs little extra, so keep the option.

## 1.4 Fluid, hybrid and deterministic neutral models
- **KU Leuven / Aalto / FZJ hybrids** target atoms in the *plasma*, where charge exchange with ions makes the fluid limit valid.
  Combined spatial + micro-macro in SOLPS-ITER [18, read]: target profiles within about 30 % of full kinetic; time per particle down
  by 3.3 and 11 (Table 2). **Molecules stay fully kinetic, and so do atoms in the void regions** (sec. 1, 3).
  Pure fluid neutrals: errors easily above 50 % in the divertor (sec. 1).
- Review poster [19, read]: spatial hybrid about x10 on a JET L-mode case; micro-macro x5-10 in simple geometry, with
  "substantial cancellation errors" (noise from + and - particles).
- I conclude: these give no ready model for D2 in a plasma-free sub-divertor. The *idea* (fluid part + kinetic correction) is what
  GSIS does deterministically.
- **GBS / KINDNES (EPFL)**: deterministic neutrals along characteristics, now being made a standalone library and benchmarked with EIRENE
  in an attached divertor: "good agreement" for D density, temperature, velocity [abstract via snippet, 20]. Full treatment in 2.2.

## 1.5 Knudsen range in real sub-divertors (watch the length used)
| Device, case | Kn | Length | Source |
|---|---|---|---|
| JT-60SA scenario #2 | < 0.5 everywhere | 45 mm gap | [1] p. 109 |
| JET, 4 plasmas | 0.2-4 | inlet gap (about 0.08 m) | [14] sec. 5.1 |
| ITER, 10 Pa | 0.001-0.18, < 0.03 under dome | local density gradient n/grad n | [1] p. 136, 139 |
| DTT | 0.008-0.028 | 0.333 m pump opening | [8] sec. 4.2 |
| W7-X, low -> high density | about 10 -> 0.07 (AEH), 5 -> 0.05 (AEP) | 0.39 / 0.21 m gap | [21] sec. 4.2.3 |

My estimate for JT-60SA (hard-sphere formula, D2 data of [1]): gas at 1.24 Pa has Kn 0.19 when cooled to 293 K and 1.0 at 1119 K; at 4.4 Pa
0.05 cold and 0.35-0.58 at the gate temperature. **So with real scenario #2 inflow we should expect Kn of about 0.05-1.** Our cases
Kn 30 to 0.1 cover most of it, but the interesting end is the low one, and hot inflow makes Kn vary a lot within one case.

## 1.6 Which quantities and accuracy matter
- Reported everywhere: pressure at pump and under dome (what gauges measure), pumped flux, returned flux per gate, effective pumping speed.
- KIT accepts 5 % scatter [8, 9]. Comparison with W7-X measurements is called "qualitative agreement" [21, sec. 4.2.4].
- The effect we want to capture is 15 % (SONIC) to 40 % (DSMC). I conclude: a model needs about 5 % or better in pressure to be useful.
- Pumped flux is a small difference. With albedo 0.9, an error of 1 % in the returned flux is about 9 % in the net flux. I conclude:
  **exact particle conservation matters more than the collision model.**

---
# Task 2. What was overlooked

## 2.1 Screening
| Method | What it is and offers here | Best source | Verdict |
|---|---|---|---|
| **Characteristics kernel matrix + GMRES + low-rank compression** | View factors extended to gas cells; one linear system instead of many sweeps. Continues the current model directly. | [4, 5] read | **Closer look (1)** |
| **Pressure-based GSIS** | Fixes GSIS for slow internal flow; tested on an ITER-like divertor shape. | [6] read | **Closer look (2)**, for the GSIS path |
| Krylov / Anderson on source iteration | Wraps around an existing sweep. Neutron transport: acceleration (DSA) degrades with strong density contrasts, Krylov proposed as the cure. | [22] read; results paper [23] snippet | Use inside (1) or DVM; test early |
| Symmetric Gauss-Seidel + multigrid | Steady BGK solver without fluid equations. 2D cavity, 40 x 40 x 20^3: 1st order 425-1090 s for eps = 1 to 1e-4, but 2nd order 1500 to 67700 s, rising steeply below eps = 0.1 | [24] Table (heat transfer in cavity) read | Weaker than GSIS at low Kn; square grid only |
| Low-rank / PGD | Kn as extra coordinate: one offline run covers all Kn. Up to x500 faster, 0.85 % memory. **Worst error in the transitional regime**: 6.5 % in flow at delta = 10, up to 12 % in thermal creep there. Straight channels only | [25] Table 1 read | Not ready; follow it |
| R13 moment equations | Fluid-like PDEs with stress and heat flux as unknowns, open FEM code, 2D meshes, in/outflow condition (eq. for u_n) | fenicsR13 [26] read | Cheap extra for the slip path. Linear only; reasonable below Kn 0.3, large errors at 0.5 [snippet] |
| Fast spectral method | Fast evaluation of the full Boltzmann collision term | [24] uses one, read | Solves a problem we do not have: collision model is not the bottleneck |
| Discontinuous Galerkin | Fewer cells per accuracy; combines with GSIS in 2D triangles | arXiv 1803.09298 [abstract] | Option inside the GSIS/FV path |
| Lattice Boltzmann | Few velocities. Fails to be local-accurate with simple walls at finite Kn; doubtful for curved walls | PRE 92 043308, arXiv 1704.03126 [snippet] | Drop |
| Low-variance (deviational) Monte Carlo | Simulates only the difference from equilibrium; noise no longer grows for slow flow. Coupled to GSIS in arXiv 2209.07733 | [abstract] | For the Monte Carlo path. Inflow at 1000-4000 K against 300 K walls is not a small deviation |
| Propagator Monte Carlo | Compresses particle flights to a cell-to-cell matrix, then linear algebra; keeps runs correlated | [27] intro read | Interesting link: EIRENE-like physics could *build* the matrix of (1) |
| Neural surrogates | SOLPS-NN etc.; needs thousands of runs. Critical review: interpolation sold as generalisation, noisy labels, few experiments | [28] abstract, conclusion read | Not now: we first need a solver to train on |
| Precomputed response matrix | For fixed gas state the response is linear. **Found no paper** doing this for collisional vacuum flow | - | With collisions the matrix depends on the solution; only for small changes |
| Network models | ITERVAC, ARIADNE | [1, 12] read | Only for ducts behind the pump |

## 2.2 Best find 1: kernel matrix along characteristics (GBS, KINDNES)
**In plain words.** A particle leaves a wall or a gas cell, flies straight, and is lost along the way with exp(-path / mean free path).
The chance to arrive in another cell or wall is a kernel. Write all of them in one matrix K and solve (I - K) x = s for
x = (density in cells, flux on walls) [4, eqs. 5, 6, 9; same system in 5]. Kernel cell to cell:
`K(x,x') = (1/r) * integral dv Phi(x',v) exp(-(1/v) * integral_0^r nu dr)`. With nu = 0 only wall-to-wall is left: the view factor model.

1. **Equation.** Steady 2D linear kinetic equation, Krook terms for ionisation and charge exchange; emission Maxwellian with *given* ion
   temperature. **Neutral-neutral collisions neglected** [4, sec. 2; 5, sec. 3].
2. **Kn and geometry.** "Valid for any neutral mean free path" [29, intro]. Tested in tokamak cross-sections on a rectangular Cartesian grid
   (TCV) [4, sec. 5]. No obstacles inside the domain, no gaps, no pump shown.
3. **Error.** Compression changes the density by < 0.25 % on the 40 x 80 grid; the grid itself matters more: up to 20 % at the walls between
   40 x 80 and 150 x 300 [4, fig. 6]. Verified with manufactured solutions, first order in cell size [5, sec. 5]. EIRENE: only an abstract [20].
4. **Cost.** Serial, one plane [4, Table 1]: 5000 cells 24 s dense / 6.8 s compressed; 20 000 cells 396 / 34 s; 45 000 cells impossible / 92 s.
   Solve 0.5-12 s dense, 0.2-4.3 s compressed. GMRES: 10 iterations without preconditioner (N = 5300). *No scan in Kn*, and ionisation
   absorbs particles, which helps convergence; we have no such sink.
5. **Mesh.** Cells everywhere in the gas; no velocity grid (one velocity integral per kernel, Gauss-Laguerre).
6. **Walls.** Absorb/re-emit plus one specular reflection. Partly absorbing gate or pump: a factor per wall element, not shown.
7. **Species.** D and D2 together [29].
8. **Noise.** None.
9. **Code.** KINDNES is described as a standalone library [20, snippet]; whether it is public is unknown.
10. **What goes wrong.** Dense matrix: assembly > 90 % of the time; memory; dropping small entries does not help [4, sec. 3].
11. **Fit.** Two-way gates, smooth response, restart, collisions-off limit: yes by construction. Conservation: must be enforced in the
    discrete kernels. Several species: shown.

**What must be added, and what is unknown.** BGK between the neutrals needs density, velocity *and* temperature per cell, and the
collision rate depends on density: 4 unknowns per cell and an outer iteration. In this fusion line I found nobody who did that; the agent
on characteristics / exchange factors should check older kinetic literature (integral-equation methods). Compression relies on smooth
kernels between far blocks; domes, louvres and shadow edges break that. Nobody tested it.

## 2.3 Best find 2: pressure-based coupled GSIS (Zhang, Wen, Wu, arXiv 2610.07658)
1. **Equation.** Shakhov, monatomic, Pr = 2/3 (eqs. 1-2) + continuity, momentum, energy with kinetic stress and heat-flux corrections.
2. **Kn and geometry.** Tube into vacuum, inlet Kn 0.886 to 8.9e-4; dynamic gas lock; divertor from ITER's public 3D-print model, helium 10 Pa,
   420 K everywhere, Kn 0.298 on 1 cm; sphere at Mach 2-10. **All inner walls isothermal with the gas: no hot inflow tested in internal flow.**
3. **Error.** Tube mass flow within 0.5-1.5 % of DSMC; gas lock within 1.3 %. **The divertor case has no reference solution at all.**
4. **Cost.** Tube: 17, 9, 7, 6 iterations at delta = 1, 10, 100, 1000 (plain iteration: 189, 484, 2796, 7847) - it gets *cheaper* at low Kn.
   Each iteration holds 5 sweeps. At delta = 1 the gain in time is only x2.2. Divertor 3D: 11 iterations, 0.34 h on 3200 cores.
5. **Mesh.** 135 000 cells (tube) to 12 million; 24^3-30x24x24 velocities. Cells may be much larger than the mean free path (57 x at delta = 100).
6. **Boundaries.** Diffuse walls, pressure and mass-flow inlets, vacuum. **Pumping probability set to zero in the divertor**, so partial
   absorption is not shown. 7. **Species.** One. 8. **Noise.** None. 9. **Code.** Data on request, no code found.
10. **What goes wrong.** Density-based GSIS: at least 2818 iterations and 13.2 h in the gas lock against 16-20 iterations, 0.35-0.44 h.
    Claimed speed-ups "60 and 30": the printed numbers give 38 and 30. "2e4 faster than DSMC" compares different machines, gases and geometries.
11. **Fit.** Strong for low Kn; conservation, gates and restart plausible; partial absorption, hot inflow and D2 still to be shown.

---
# 3. Limits of this report
- KIT's 2020 paper on DVM vs DSMC, the 2017 JET paper and the JT-60SA paper [13] could not be opened (site blocks or no answer). DVM facts come from slides.
- KINDNES: abstracts only. Kn values in 1.5 use different lengths and must not be compared directly.
- Hardly any fusion paper validates temperature or velocity fields; fluxes and pressures only.

# 4. Own check: does GMRES beat source iteration? (toy, support only)
1D slab, isotropic re-emission without loss, density only, open ends, both solved to 1e-3 true error, 1 cell per mean free path
(`/tmp/claude-2538070/papers/scout/krylov.py`):

| thickness / mean free path | 1 | 3 | 10 | 30 | 100 | 200 |
|---|---|---|---|---|---|---|
| source iteration | 15 | 45 | 262 | 1693 | 17344 | 68175 |
| GMRES, no preconditioner | 4 | 6 | 12 | 23 | 71 | 136 |

At Kn 0.1 our sub-divertor is about 0.6 m / 4 mm = 150 thick: of order 100 GMRES iterations against tens of thousands. So for Kn >= 0.1
plain GMRES may already be enough, without GSIS. Not shown: 2D, velocity and temperature unknowns, the outer iteration.

# 5. Published numbers to check a code against
- Square channel, Poiseuille and thermal-creep flow rates, delta 0.001-40, Sharipov 1999 values: [25] Table 1. **Easiest first test.**
- Tube into vacuum, delta 1 / 10 / 100: mass flow 0.197 / 0.330 / 0.898 (DSMC): [6] tube table. Needs an axisymmetric or 3D code.
- W7-X 2D pumped fluxes, DVM and DSMC: [2] p. 10; geometry only as a figure.
- JT-60SA 2D: [1] Tables 5.2, 5.3 and figs. 5.16-5.28. Closest to our case; figures must be digitised, beware the inconsistent inputs.
- Heat transfer in a square cavity, BGK: [24], plots only.

**Implementation on top of the 2D view factor model (find 1).** (a) triangulate the gas, about 1 cell per mean free path; (b) extend the ray
tracing to wall-cell and cell-cell with exp(-optical path); (c) scale rows for exact conservation; (d) GMRES for fixed rate and
temperature, first density only, then u and T; (e) outer iteration for rate and temperature. Estimate: 0.6 x 0.3 m at 4 mm is about
11 000 cells, so 1 GB per dense kernel and up to 16 kernel blocks: compression or matrix-free tracing is needed at Kn 0.1, not at Kn 1.

# 6. Sources
1. C. Gleason-Gonzalez, PhD thesis KIT, publikationen.bibliothek.kit.edu/1000152187 [read: sec. 2 parts, 5.1, 5.2 parts]
2. S. Varoutis et al., slides 3rd Fusion HPC Workshop, Dec 2022 (hpcfusion.bsc.es) [read]
3. C. Tantos et al., slides, same workshop, DEMO transient DVM [read]
4. GBS hierarchical matrices, arXiv 2508.11564 (2025) [read in full]
5. M. Giacomin et al., GBS code, J. Comput. Phys. 2022, arXiv 2112.03573 [neutral sections read]
6. Y. Zhang, Y. Wen, L. Wu, arXiv 2610.07658 (Oct 2026) [introduction, model, results, conclusion read; scheme skimmed]
7. C. Tantos et al., DIVGAS, IAEA TM Divertor Concepts 2025, contribution 37588 [abstract]
8. C. Tantos et al., Nucl. Fusion 64 (2024) 016019, open access [parts read]
9. S. Varoutis et al., Nucl. Fusion 65 (2025) 076001, open access [parts read]
10. C. Day et al., IAEA FEC 2016, FIP/P4-42 [abstract]   11. idem, summary slide [read]
12. C. Day et al., ITERVAC, IAEA FEC 2006, IT/P2-12 [parts read]
13. C. Gleason-Gonzalez et al., ProVac3D / DIVGAS / NEUT2D on JT-60SA, Fusion Eng. Des. 2016 [snippet]
14. F. Bonelli et al., IAEA FEC 2016, FIP/P4-44 [read]; journal: Nucl. Fusion 57 (2017) 066037
15. A. Kukushkin et al., IAEA FEC 2004, IT/P3-24 [sec. 2 read]
16. S. Varoutis et al., Fusion Eng. Des. 121 (2017) 13, doi 10.1016/j.fusengdes.2017.05.108 [snippet]
17. D. Umezaki et al., IAEA-CN-316/2801 (2025) [parts read]
18. N. Horsten et al., combined spatial / micro-macro hybrid, Contrib. Plasma Phys. 2022 (Aalto repository) [parts read]
19. D. Borodin et al., IAEA FEC 2020 poster; journal Nucl. Fusion 2022 [parts read]
20. KINDNES, indico.ukaea.uk events 449 (contr. 1329) and 740 (contr. 2224), 2026 [snippet; site did not answer]
21. S. Varoutis et al., Nucl. Fusion 64 (2024) 076011, open access [parts read]
22. J. Warsa, T. Wareing, J. Morel, degraded effectiveness of DSA, Los Alamos report, osti.gov/servlets/purl/976407 [parts read]
23. Same authors, Krylov methods, Nucl. Sci. Eng. 147 (2004) 218 [snippet]
24. Symmetric Gauss-Seidel for steady Boltzmann, arXiv 2409.01910 (2024) [examples read]
25. L. Yin, W. Su, PGD, arXiv 2607.10085 (2026) [introduction, results read]
26. L. Theisen, M. Torrilhon, fenicsR13, arXiv 2007.05944 [model and boundary sections skimmed]
27. G. Parker et al., propagator Monte Carlo, arXiv 2512.09334 [introduction read]
28. Machine learning for rarefied gas transport, arXiv 2606.14039 [abstract, conclusion read]
29. A. Coroado, P. Ricci, arXiv 2110.13335 [parts read]

**Wanted from the user, in this order**
- C. Tantos et al., "Deterministic and stochastic modeling of rarefied gas flows in fusion particle exhaust systems", J. Vac. Sci. Technol. B 38(6),
  2020, doi 10.1116/6.0000491. *Direct test of BGK/DVM against DSMC in our kind of geometry.*
- [16], open copy iris.polito.it/handle/11583/2986901: EIRENE against DSMC, with the Kn condition.
- [13], open copy scipub.euro-fusion.org, WPSACP16_15285: JT-60SA, collisions on/off.
- KINDNES slides, indico.euro-fusion.org event 3636, contribution 15323: state of the code, plans for neutral-neutral collisions.
- C. Wersal, P. Ricci, Nucl. Fusion 55 (2015) 123014, open copy infoscience.epfl.ch/record/213661: original kernels.
- [23]: iteration counts of Krylov against accelerated source iteration.

# 7. Conclusion for this case
- **Working point:** real JT-60SA scenario #2 lies at Kn of about 0.05-1 on the 45 mm gap, with gas entering at 1100-2000 K. Quite sure of the
  range (one DSMC study plus my estimate); not sure of the exact inflow temperature.
- **Closer look 1: kernel matrix + GMRES.** Best match with the current model, no noise, no velocity grid. Probably attractive for Kn >= 0.1;
  below that memory and mesh grow fast. Moderately sure. Would change my mind: BGK with temperature unknowns converging badly, or the
  matrix not compressing in our geometry.
- **Closer look 2: pressure-based GSIS.** Best evidence at low Kn, little gain near Kn 1. Moderately sure. Would change my mind: failure
  with partly absorbing pumps or hot inflow, both untested.
- **Baseline to beat:** KIT's plain DVM (28 x 28 velocities, 2-3e4 cells). Simple and shown to be accurate. Any new method should first
  reproduce this, and the comparison of cost should be against it as well as against EIRENE.
