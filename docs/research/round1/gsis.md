# GSIS as accelerator (round 1)

Labels: **[P]** the paper shows it (text read in LaTeX source). **[I]** my conclusion. **[abstract]**, **[snippet]**, **[memory]** = not read properly.
Papers are cited by arXiv number, titles in section 6. Equation numbers were counted from the LaTeX source, so they can be off by one or two from the PDF; tables are named by section.
Rarefaction parameter delta = 0.886/Kn. CIS = plain iteration (source iteration). DVM = discrete velocity method. mfp = mean free path.

## 1. The method

**In plain words.** With collisions, a kinetic solver computes the flight of the molecules with the collision source of the previous iteration, then updates the source, and repeats. Each sweep carries information about one mean free path. At small Kn this takes thousands of sweeps. GSIS adds fluid equations after each sweep. They carry information across the whole domain at once. The part of stress and heat flux that Navier-Stokes-Fourier (NSF) does not describe is taken from the kinetic solution, so the fluid equations are not an approximation at convergence. GSIS is an accelerator, not a physical model: the physics is that of the kinetic equation under it.

**One iteration** (1906.05280 Sect. 3; nonlinear form 2004.10530):
1. Kinetic sweep, f(k) -> f*.
2. From f*: density, velocity, temperature, stress, heat flux, and the fluxes at the boundaries.
3. Higher-order terms (HoT):
   - Old way: from the moment equations for stress and heat flux, needs space derivatives of higher moments (1906.05280 eqs 17-21).
   - Now used everywhere: `HoT_sigma = sigma(f*) - sigma_NSF(W*)`, `HoT_q = q(f*) - q_NSF(W*)` (2004.10530 eqs 25-28, "scheme II"). Simple, and works for any collision operator [P].
4. Solve the conservation laws with `sigma = sigma_NSF(W) + HoT`, `q = q_NSF(W) + HoT` (1906.05280 eqs 13-16; 2004.10530 eqs 17-23) -> new W.
5. Correct only the equilibrium part: `f(k+1) = f* + beta [ f_M(W_new) - f_M(W*) ]` (beta form: 2004.10530 eq 34 and its Sect. 4.3; 2610.07658 eq 14 with beta = 1).

**Why Newton's and Fourier's law must appear explicitly.** Taking stress and heat flux straight from f* does not accelerate (1906.05280 Sect. 3; 2003.09958 Sect. 3.2) [P].

**Walls and openings in the fluid equations** went through four versions, a sign that this is the hard part [I]:
| Version | Treatment | Problem named by the authors |
|---|---|---|
| 1906.05280, 2004.10530 | values near the wall frozen from the kinetic step (nonlinear cavity: 4 cell layers left out) | wall region sets the speed |
| later | flux of the kinetic step + feedback of increments (2311.02605 eq 28) | still slow: 85 iterations against 34 |
| 2311.02605 "GBT" | incoming f at the wall rebuilt from W, stress, heat flux; wall density from zero net flux (eqs 29-47) | 2601.13870 Sect. 1: flux not consistent with the velocity grid, "deteriorating fidelity and robustness at high Knudsen numbers", oscillations |
| 2601.13870, 2610.07658 | exact half-range kinetic flux + increment of Maxwellian half-range moments, closed form (2601.13870 eqs 26-43; 2610.07658 eqs 33-38) | newest, equals the kinetic flux at convergence |

- **Open boundary:** the incoming half of the flux stays fixed, the outgoing half is updated (2601.13870 eqs 36, 43) [P]. This is what a gate with a given EIRENE inflow needs [I].
- **Partly absorbing surface:** kinetic side published, `f_out = (1 - zeta) x diffuse wall emission` (2409.05895 pump condition, about eq 16) [P]. For the fluid side I found no written formula; 2409.05895 refers to 2311.02605, which treats walls and inlets/outlets only. With the newest version it should follow by multiplying the re-emitted density by (1 - zeta) [I, untested].

## 2. The 11 questions

**1. Which equation?** Whatever the kinetic step solves: linearized Boltzmann and Shakhov (1906.05280), nonlinear Shakhov (2004.10530, 2610.07658), Rykov for D2 with rotation (2409.05895), Li model for mixtures (2405.01099), charge exchange/ionization of D atoms on a fixed plasma (2411.08575). Pure BGK only in analysis (2003.09958).

**2. Tested Kn and geometry?** Kn ~1e-4 to 10. Relevant to us:
- 2D: lid-driven cavity (several papers), eccentric cylinders, cavity with obstacle (2310.18916), pressure-driven mixture channel (2405.01099), slab of edge plasma (2411.08575).
- 3D: tube into vacuum, gas lock, ITER-like divertor (2610.07658); DTT divertor with D2 and absorbing pump, Kn 0.043, 0.43, 4.3 (2409.05895).

**3. Error, against what?**
- Tube into vacuum, mass flow against DSMC: 0.5 / 1.2 / 1.5 % at delta 1 / 10 / 100, and 0.6 % against Fluent at 1000 (2610.07658 Sect. 4.1 table). Best accuracy evidence.
- Gas lock net flow against DSMC: 0.4 % and 1.3 % (10 and 100 sccm), 0.7 % against Fluent (1000 sccm) (2610.07658 Sect. 4.2 table).
- Pipe reduced flow: 0.397 against 0.405 (DSMC) and 0.419 (other deterministic) at delta 1, so 2 to 5 %; about 1 % at delta 10, 0.2 % at 100 (2311.02605 Sect. 4.3).
- **Both divertor papers show no comparison of the flow or the pumped flux with DSMC**, only grid convergence and cost (2409.05895; 2610.07658 Sect. 4.3).

**4. Iterations and cost as Kn drops?** CIS / GSIS, from the tables:
| Case | Kn | CIS its | GSIS its | time gain |
|---|---|---|---|---|
| 2D cavity, linear, 1 core (1906.05280 Sect. 4.2) | 8.9 | 14 | 13 | 0.9 |
| | 0.89 | 14 | 16 | 0.7 |
| | 0.089 | 99 | 31 | 2.5 |
| | 0.0089 | 1823 | 36 | 22 (3176 s -> 144 s) |
| 2D cavity, nonlinear, 1 core (2004.10530 Sect. 5.4) | 1 | 24 | 23 | 0.5 |
| | 0.075 | 226 | 52 | **0.3 (slower)** |
| | 0.0027 | 40917 | 234 | 12 |
| 2D edge plasma, 40 cores (2411.08575 Sect. 4.2) | 1 | 68 | 38 | 1.2 |
| | 0.1 | 189 | 43 | 2.7 |
| | 0.01 | 743 | 62 | 6.8 |
| | 0.001 | 2114 | 79 | 19 |
| Tube into vacuum (2610.07658 Sect. 4.1) | 0.89 | 189 | 17 (*) | 2.2 |
| | 0.089 | 484 | 9 (*) | 9.5 |
| | 0.0089 | 2796 | 7 (*) | 69 |

(*) Each of these contains 5 or 10 kinetic sweeps, so true sweeps are 5-10 times higher. 2607.21277 also hides 3 sweeps per iteration. Quoted iteration counts cannot be compared between papers [I].

- **Theory.** Error per CIS iteration -> 1 - K^2/2 at small K. GSIS ~K^2 at small K but -> 1 at **large** K, so the correction must be damped, beta = min(K, Kth)/K; then < 0.5 everywhere (2003.09958 Sect. 3, linear BGK, infinite periodic domain, no mesh, no walls) [P].
- **Nonlinear proof** (2612.36571): 1D periodic, near a uniform state, finite number of Fourier modes, small Kn. No walls or mesh, so it does not cover our case [I].
- **Independent test** (Cai/Wang group, 2607.03910 Sect. 5): GSIS iterations do grow slowly as Kn goes 1 -> 0.001: 7, 10, 18, 38 (Fourier flow) and 8, 14, 23, 56 (Couette).
- **False convergence** of CIS: a residual eps can hide a true error of 2 eps/K^2 (2003.09958 Sect. 2). In 2405.01099 (shock) CIS passed the criterion while the profile was not converged. A plain iteration needs a check on the balance, not only on the residual [I].

**5. Mesh and velocity grid?**
- *Bulk cells larger than the mfp: shown.* Fourier flow, cells of 5 mfp: CIS 9 % (density) and 16 % (heat flux) wrong, GSIS within 1 % (1906.05280 Sect. 4.1). Tube with cells up to 57 mfp: 1.5 % against independent DSMC, while CIS on the same mesh is 34 % wrong (2610.07658 Sect. 4.1).
- *Not free of the mfp near walls.* Knudsen layers still need cells ~mfp (2003.09958 Sect. 4). Couette with an unresolved layer: bulk gradient fine, wall velocity defect 0.229 instead of 0.354 (Sect. 5.3). Temperature-driven flow: wrong vortex pattern unless the layer is resolved (Sect. 5.4).
- The "asymptotic preserving" argument assumes the fluid equations are solved exactly (Sect. 4); in practice the order of the fluid scheme sets the error (Sects 5.2-5.4).
- Velocity grid: DTT divertor 40^3 -> 10^3 Gauss-Hermite points at Kn 0.043 (354 -> 4 core-h), but 36x10x18 needed at Kn 4.3 (44 core-h) (2409.05895 Sect. 4). 2D cavities used 28^2 to 64^2.

**6. Absorbing walls, pumps, openings?** Pump with absorption 0.05, 0.1, 0.3 plus gas entry gaps at given density and temperature: yes, 92-98 iterations at Kn 0.043 (2409.05895). Vacuum outlets, mass-flow and pressure inlets: yes (2610.07658, where the pump itself absorbs nothing). 2D slab with an absorbing side: yes (2411.08575). Gates at 0.5 absorbance with a free inflow spectrum: not found.

**7. Several species?** Two species: yes (2405.01099, mass ratio up to 1000, 19-37 iterations at Kn 0.05 in a 2D pressure-driven channel, CIS 530-14487). Small deviations from DSMC for the heavy species in the nozzle. More than two: I found none that I read.

**8. Noise?** None when the kinetic step is deterministic. Noise only in the DSMC-coupled versions (other path).

**9. Open code?** None found. 2610.07658: "Data will be made available on request". dugksFoam (OpenFOAM, open) is DUGKS, not GSIS [snippet].

**10. What goes wrong?** See section 3.

**11. Section 4 requirements.**
| Requirement | Verdict |
|---|---|
| 1 gates both ways, return by speed/direction | Yes if the kinetic step keeps f at the gate. GSIS itself only sees moments |
| 2 particles and energy conserved | Yes with the newest boundary treatment at convergence; in older versions kinetic and fluid wall fluxes differ [P 2601.13870] |
| 3 more species | Published for two, needs one set of fluid equations per species |
| 4 smooth response | Deterministic, so expected [I]. Limiters and local beta are switches; nobody tested this |
| 5 restart | Natural for an iteration [I]; papers start from a fluid solution plus some CIS steps |
| 6 collisions off = view factors | Rests on the kinetic step: beta = 0 leaves the plain kinetic iteration |

## 3. Limits and criticism

1. **Slow internal flow was a real failure, admitted by the authors.** Gas lock: older GSIS >= 2818 iterations and 13 h, new pressure-based one 16-20 (x10 sweeps) and 0.35-0.44 h on 640 cores; divertor >= 23.7 h against 0.34 h (2610.07658 Sects 4.2-4.3). Most earlier success is in fast flow. Our flow is slow and internal, so the choice of fluid solver matters [I]. Against this: 2D slow channels in 2405.01099 did converge in ~20-37.
2. **Instability at high Kn and at corners.** HoT are large there and the fluid equations become stiff. Fixes: limiter delta/max(10, delta) (1906.05280), beta (2003.09958), smooth switch (2004.10530), extra sweeps and reset of negative f (2610.07658). These are tuned per paper [I].
3. **No gain, or a loss, at Kn > ~0.5**, small gain near 0.1 (table above). 2310.18916 Sect. 5.1 agrees: at Kn 0.5 plain DVM 0.18 against GSIS 0.22 core-h; at 0.005 3.95 against 0.07.
4. **"10^4 times faster than DSMC" is not a like-for-like number.** 2409.05895 (abstract says 3 orders, text 4) and 2610.07658 compare core-hours with a published DSMC run of 40 M cells on a more complete geometry.
5. **Almost all evidence is from one group.** Outside it: 2607.03910 (tested GSIS, works in 1D/2D; got code from Wu), 2311.14138 (Gauss-Seidel sits between CIS and GSIS, no fluid solver, advised for Kn >= 0.05), 2410.00678 (below), 2609.24183 (review by Guo and Xu, positive, no new test). I found no paper that sets out to criticise GSIS.
6. **Fluid solve is not always free:** 200-1000 inner iterations each; it decides the cost at high Kn in 2D with few velocities (2004.10530 Sect. 5.4).

**Other accelerators**
- *Diffusion synthetic acceleration (neutrons):* the origin. For flow along a channel (Poiseuille) there is one scalar diffusion equation, error -> 0 at both small and large Kn; CIS/SIS 15x at delta 10, 220x at 50 (1612.04488 Sect. 3; 2003.09958 Sect. 3). For general flow the continuity equation is not diffusive, which costs that property. The user's 2D case is in-plane flow, so it needs the full GSIS, not the simple version [I].
- *High-order/low-order (HOLO):* fluid equations closed directly with kinetic stress and heat flux. Iterations independent of collision rate at small time steps, but no convergence at large ones; the authors name NSF terms "following the GSIS approach" as a possible cure (2410.00678 Sect. 5.2 table, conclusions). Independent support for the core idea of GSIS.
- *Newton + synthetic* (2607.03910): 1.3-3.6x less CPU than GSIS with the full Boltzmann operator. There the collision integral dominates, so this does not carry over to BGK [I].
- *Unified schemes:* other path. 1906.05280 says implicit UGKS reaches the same coarse-mesh accuracy with a more complex flux.
- *Krylov/GMRES or Anderson on the plain iteration:* I found no comparison with GSIS. For a linearized BGK model this is an obvious cheaper competitor to check [I].

**User's BGK hypothesis.** No paper read here tests BGK against Shakhov for diffuse walls. All use a model with the right Prandtl number, as it costs nothing extra in GSIS. The GSIS path neither supports nor refutes it.

## 4. Published numbers to check a code against

1. **Tube into vacuum, L/R = 10**, dimensionless mass flow (DSMC): 0.197 / 0.330 / 0.898 at delta 1 / 10 / 100; NS 1.267 at 1000 (2610.07658 Sect. 4.1 table). Needs axisymmetry.
2. **2D cavity**: iteration table above; fields in figures (1906.05280 Sect. 4.2, 2004.10530 Sect. 5.4). Cavity with square obstacle against DSMC, figures (2310.18916 Sect. 5.1).
3. **1D Fourier and Couette**: temperature jump coefficient 1.954 (Maxwell molecules), 1.892 (hard spheres) (1906.05280 Sect. 4.1); Couette centre gradient 1.955-1.957, wall defect 0.354 (2003.09958 Sect. 5.3 table). Good first test.
4. **2D slab with absorbing side**: iteration/time table and fields (2411.08575 Sect. 4.2).
5. **2D pressure-driven channel, two species, Kn 0.05**, length/width 5, pressure ratio 2: iteration table, contours only (2405.01099 Sect. 5.4).
6. **JT-60SA sub-divertor itself:** Gleason-Gonzalez et al. 2016 compare a collisionless code (ProVac3D) with collisional DSMC (DIVGAS) in simplified JT-60SA sub-divertor geometry. A companion IAEA contribution (Day et al.) reports deviations above a factor 2 from collision-free for Kn 0.1-1 **[snippet only; the open EUROfusion copy did not respond and IAEA refused the download]**. Possibly the missing collision reference, see section 6.

## 5. On top of a 2D view factor model

- **Kinetic step must give**, per gas cell: density, velocity, temperature, stress, heat flux; per boundary element: half-range fluxes of mass, momentum and energy. A view factor model gives wall-to-wall transfer only, so a gas mesh is needed anyway [I].
- **Kinetic step by characteristics:** GSIS uses only moments of f, and 2612.36571 writes the kinetic solution along characteristics in its proof. So it should combine. **I found nobody who did it** in 2D with a view factor or characteristics kernel. If a kernel with stored exchange factors keeps no f, stress and heat flux need their own kernels [I].
- **Consistency:** kinetic and fluid step must agree on the discrete boundary flux, otherwise accuracy and stability suffer (2601.13870). With finite volumes in both this is natural. With characteristics it is extra work [I].
- **Fluid solver:** 2D compressible NSF with source terms, implicit, suited to very slow flow, on the same (probably unstructured) mesh. This is the largest piece of work, more than the kinetic correction [I]. The pressure-based solver of 2610.07658 (eqs 18-58) is the published recipe for slow internal flow.
- **Order of work** [I]: plain kinetic iteration first (valid at every Kn, only slow), then GSIS if the sweeps are the bottleneck.

**Does our case need it?** [I, estimate only]
- Kn 0.1 on the 45 mm gap = mfp 3-4 mm = Kn ~0.006-0.0075 (delta ~120-150) on the 0.6 m sub-divertor. Tables suggest roughly 1000 to several thousand CIS sweeps there, against tens with GSIS.
- Kn 1 on the gap = Kn ~0.075 on 0.6 m: 100-500 CIS sweeps, gain about 1-10.
- Kn 3-30 on the gap: a few tens of sweeps, no gain.
- Absorption at gates and pump should shorten this: with strong ionization CIS needs far fewer iterations (2411.08575 1D table). Nobody tested gate absorption.
- So GSIS pays only at the dense end of the scan. Coarse-mesh accuracy there may be worth as much as the iteration count: cells of ~3 mm over 0.6 m x 0.6 m are ~40,000, which is still possible in 2D.

## 6. Papers

**Read fully or nearly:** 1906.05280 (Su et al. 2020, original), 2003.09958 (Su, Zhu, Wu 2020, convergence and coarse mesh), 2004.10530 (Zhu et al., nonlinear), 2311.02605 (Liu et al., boundary treatment), 2409.05895 (DTT divertor), 2411.08575 (Wen, Zhang, Wu, plasma edge), 2610.07658 (Zhang, Wen, Wu 2026, pressure-based), 2612.36571 (Liu et al. 2026, proof).
**Read in parts:** 2601.13870 (boundary conditions: introduction, method), 2405.01099 (mixtures: introduction, tests, conclusions), 2310.18916 (parallel solver, cost), 2607.03910 (Newton: introduction, method, results), 1612.04488 (linear SIS: results), 2410.00678 (HOLO: iteration results, conclusions), 2311.14138 (Gauss-Seidel: abstract, conclusions), 2501.02245 (adaptive GSIS: results), 2607.21277 (axisymmetric: cost), 2609.24183 (review: GSIS section).
**Seen in search only:** 2611.30491, 2511.18433 (adjoint GSIS, for later optimization), 2610.04880 (high-order GSIS mixtures).

**Also useful:** 2501.02245 switches to plain Navier-Stokes where local Kn < 0.01; at 0.05 the flow field is visibly wrong although drag barely changes (hypersonic only). Relevant to the user's idea of stretching the fluid model.

**Wanted from the user**
1. C. Gleason-Gonzalez, S. Varoutis, X. Luo et al., "Simulation of collisional effects on divertor pumping in JT-60SA", Fusion Eng. Des. 109 (2016) 693-699. DOI not verified. Open preprint in a browser: scipub.euro-fusion.org, EFCP150614.pdf. **Highest priority: same machine, collisions against no collisions.**
2. C. Tantos et al., "3D numerical study of neutral gas dynamics in the DTT particle exhaust using the DSMC method", Nucl. Fusion 64 (2024) 016019, 10.1088/1741-4326/ad0c80. DSMC reference that the GSIS divertor papers did not compare flows with.
3. J. Lihnaropoulos, S. Naris, D. Valougeorgis, "Formulation and stability analysis of rapidly convergent iteration schemes for the 2-D linearized BGK equation", Transp. Theory Stat. Phys. 36 (2007) 513-528, 10.1080/00411450701468415. Accelerator for 2D linear BGK from another group.
4. M. L. Adams, E. W. Larsen, "Fast iterative methods for discrete-ordinates particle transport calculations", Prog. Nucl. Energy 40 (2002) 3-159, 10.1016/S0149-1970(01)00023-3. Review of accelerators.
5. S. Varoutis et al., "Rarefied gas flow through short tubes into vacuum", J. Vac. Sci. Technol. A 26 (2008) 228-238, 10.1116/1.2830639. Test data.

## 7. Conclusion for this case

- GSIS is a sound **second step, not a first one**. It cannot replace the choice of kinetic step, and gives nothing at Kn >= ~0.5 on the domain size.
- At the dense end (gap Kn ~0.1) it should cut sweeps from thousands to tens and allow cells larger than the mfp away from walls.
- Price: a good 2D fluid solver for slow flow, consistent wall and gate fluxes, and tuning for stability. No open code found.
- Best documented route: finite volume DVM + scheme II HoT + half-range boundary increments (2601.13870) + a pressure-based fluid solver (2610.07658). GSIS on characteristics or view factors looks possible but is unpublished as far as I found.

**How sure.** High that it accelerates at small Kn (many tables, one independent test). High that it does not help at Kn >= 0.5. Medium that it stays stable in our geometry. Low on accuracy in a divertor (never checked against DSMC).

**What would change my mind.** Plain iteration converging in a few hundred sweeps at gap Kn 0.1 thanks to gate absorption (then skip GSIS). Krylov or Anderson acceleration doing the same job without a fluid solver. Or the kinetic step turning out to need so few cells and velocities that thousands of sweeps are cheap.
