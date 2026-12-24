# GSIS and fluid models, in particular AFN (2026-12-24)

Research only, nothing built. **[P]** the paper shows it, **[S]** the SOLPS-ITER source or its documentation, **[I]** my conclusion, **[T]** small own check.
How a paper was read is in section 8. AFN = Advanced Fluid Neutral model. CX = charge exchange. mfp = mean free path. HoT = higher-order terms.
`B/` = `solps-iter/modules/B2.5/src/`, `E/` = `solps-iter/modules/Eirene/src/`, `D/` = `solps-iter/doc/AFN_BCs_documentation/LaTeX_source_code/`.

## Short answer
| Coupling | Possible? | Worth it? |
|---|---|---|
| a. AFN in the plasma, our D2 model in the sub-divertor | Yes, but only with EIRENE in between. By input alone as far as the source shows; not run | Yes, later, if atoms in the plasma cost most of the time |
| b. GSIS with the AFN equations as fluid part | Yes in principle; close relatives exist. Needs changes in B2.5 and EIRENE | Not now: a research project of its own |
| c. Fluid D2 in the dense part, kinetic elsewhere | Yes | No: in 2D the kinetic model is already as fast |

- **AFN is the right partner for atoms in the plasma and the wrong one for D2 below the gates** (section 5).
- In its linear form our preconditioner already *is* the GSIS correction step (section 1). Full GSIS would bring us little.

## 1. What full GSIS exchanges, and what we lack
**One round** [P, 2004.10530; 2411.08575 eqs for HoT and corrected equations]:
1. Kinetic solver -> fluid solver: density, velocity, temperature, and `HoT = stress(f) - Newton's law`, the same for the heat flux with Fourier's law; fluxes at walls and openings.
2. Fluid solver: conservation laws with Newton + HoT and Fourier + HoT -> new density, velocity, temperature.
3. Fluid -> kinetic: only the equilibrium part of f is shifted to the new values.
Walls (newest version): half-range kinetic flux plus a Maxwellian increment; at an opening the incoming half stays fixed (gsis.md section 1).

**Correction to our own notes.** They say that no kinetic stress and heat flux enter our fluid equations. Formally true, but for a linear problem it makes no difference [I, T]:
- GSIS: `div[F_NSF(W_new) + F(f*) - F_NSF(W*)] = S`. The flight itself gives `div F(f*) = S + nu (W_old - W*)`.
- Subtract: `div F_NSF(W_new - W*) = nu (W* - W_old)`. That is the equation in `collisions/synthetic.py` (source nu r). The HoT are hidden in the residual r.
- Check in a 1D slab, 1, 10 and 100 mfp thick: both forms give the same iterates to 1e-12 (12, 11, 20 iterations). Density only, same discrete fluxes in both.

Limits (reviewer): `synthetic.py` leaves out the terms with gradients of the background flow, so for hot drifting inflow it only approximates the GSIS step; and the 1D check
tests the algebra, not our code. The converged answer does not depend on the preconditioner.

**What really differs**
| | Published GSIS | Ours |
|---|---|---|
| Fluid step | non-linear flow solver | linearised around the present state, inside Newton |
| Outer iteration | plain repetition, sometimes damped | GMRES, which also corrects a poor fluid step |
| Walls, openings | from kinetic half fluxes | slip and jump coefficients |
| Final answer | set by the fluid mesh as well: cells >> mfp allowed | that of the kinetic DG solver |

**Would it help us?** [I]
- *Speed:* hardly. 0.2-3 s for most cases. Possible gain only for dense hot inflow (869 sweeps, 17 s at Kn 0.05), from a non-linear fluid step.
- *Accuracy:* no, the same kinetic equation is solved. Cells much wider than the mfp could profit, but we do not need them in 2D.
- *A model to pass on:* the HoT can also be computed afterwards from our finished solution, but hold only near that state. For EIRENE the gate response is more useful.

## 2. Has this been coupled to an existing fluid code?
| Work | What the kinetic side gives | Existing fluid code? |
|---|---|---|
| **Micro-macro in SOLPS-ITER** (Horsten et al. 2022) | stress and pressure corrections for the atoms, from EIRENE | **Yes, B2.5. Closest example** |
| Athena radiation (1201.2222, 1201.2223) | Eddington tensor (pressure closure) from a ray solver, for the moment equations | Yes, a fluid (MHD) code |
| Docherty et al. 2016, gas in micro channels | stress and heat flux corrections from DSMC, their eqs 4-5: **same form as HoT** | not clear from what I read; about 3 rounds in the Couette test |
| GSIS + k-omega turbulence (2408.08219), also with DSMC (2503.10478) | HoT | fluid *model* extended, their own solver |
| UEDGE with Monte Carlo neutrals (2407.10936; Joseph et al. 2017) | sources only, no closure | Yes |
| **GSIS for D atoms on a fixed plasma** (Wen, Zhang, Wu, 2411.08575) | HoT, charge exchange, ionisation, recombination | No: own solver, plasma frozen |

- **I found no GSIS in which a production flow or plasma code solves the macroscopic equations.**
- Relatives: HOLO (stress straight from the kinetic side) fails at large time steps, its authors name GSIS as a possible cure (2410.00678, conclusions) [P]. NDA / CMFD in neutron
  transport has long been run with Monte Carlo as well, with known stability problems [snippet]. UGKS / UGKWP are complete solvers of their own, not a closure for an existing code [I].
- Monte Carlo, DIG (2407.06818): 50 DSMC steps, average over about 100 samples, fluid solve with HoT, then shift and scale the particle velocities. Analysis: error at least 5 times smaller per cycle (2511.19061, abstract).
- EIRENE follows single histories and keeps no particle population that can be shifted, so DIG does not carry over directly [I].
  What could: EIRENE's neutral-neutral BGK iteration uses n, u, T of the previous round. A fluid step could correct those values. GSIS with low-variance DSMC for the linearised BGK equation does that (2209.07733, abstract). For EIRENE I found nobody who tried [I].

## 3. AFN
**Equations** (Horsten et al. 2022 eqs 10-14 without the kinetic terms; Horsten et al., EPS 2016, P2.053) [P]
- Particles: `div(n V) = S_n` (recombination, dissociation, minus ionisation). Parallel momentum: convection + viscosity = - parallel pressure gradient + CX friction with the ions + curvature terms.
- Across the field (radial, diamagnetic) no momentum equation but **pressure diffusion**: `n V = -D_p grad(n T)`, `D_p = 1 / [m (nu_cx + nu_ion)]`.
- Energy: added to the ion equation with T_atom = T_ion (`b2mn_tn_style` 0, default), or a separate equation for the atoms (2) (`B/documentation/b2cdci.F`) [S].
- In the source: `D = T / [m (n_i K_cx + n_e K_ion + nu_nn)]`; pressure diffusion D/T, viscosity m n D, heat conduction 2.5 n D (`B/transport/b2tqna.F` 3018-3106); poloidal part by projection (`B/transport/b2trno.F` ~276) [S].

**Walls** (`D/theory.tex`) [S]: incoming ions are a truncated Maxwellian plus sheath acceleration; incoming atoms a truncated drifting Maxwellian (default) or a diffusion form (low Kn). Folded with the
TRIM reflection data: part returns fast, the rest would leave as molecules. AFN has none, so these become atoms of 3 eV at once. Pumping removes the thermal part first, as EIRENE does.

**Species:** atoms of one hydrogen isotope. "A fluid description for the molecules is also still missing" (solps.tex, Advanced fluid neutrals); mixtures not developed [S].

**Validity** (Kn = CX mfp / length)
- Below 0.01 strictly valid, 0.1 transition, 1 kinetic effects dominate (Van Uytven et al., EPS 2021) [P]. Other studies are cited for "valid below 1" (Horsten 2022, section 3.1).
- Fluid only: errors easily above 50 % in the divertor (Horsten 2022, section 1); JET strike point up to about 150 %, 20-40 % with the spatial hybrid (Horsten 2021, abstract) [P].
- Our JT-60SA runs [T, table 2 of Horsten 2021 for 3 eV atoms]: CX mfp in the outer divertor region median 10 / 5 / 4 mm (run1 / 5 / 8), 90 % of the cells below 86 / 33 / 23 mm.
  In the plasma cells nearest to gate 1: 13 / 6 / 4 mm. With L = 0.1 m that is Kn 0.04-0.13: usable at high density, doubtful in run1.

**Hybrids: what goes between B2.5 and EIRENE** ("not found" = not in this search)
| Version | To EIRENE | Back to B2.5 | In this source tree? |
|---|---|---|---|
| Spatial (Horsten 2021) | fluid atoms leaving the plasma grid, sampled from a truncated Maxwellian; recycled molecules | plasma sources; atoms from dissociation if treated as fluid | yes, `b2mn_spatial_hybrid` |
| Automatic (Van Uytven 2022) | recycled atoms, share by local Kn with fixed length `l_macro_afn` | the rest is fluid | yes, `B/modules/b2mod_recycle.F` 1650-1679 |
| Condensation (EPS 2021) | - | particles, parallel momentum, energy of atoms stopped after a CX with mfp/L below a limit | yes, `E/particle-tracing/eirmod_collide.F` 700-720; `eirmod_infcop.F` ~3267-3295 |
| Micro-macro (Horsten 2022) | n, u, T of the fluid atoms | corrections to stress, pressure, temperature | **not found** (searched for the terms) |

**Micro-macro against GSIS**
- Same idea: f = fluid part + correction, and the correction closes the fluid equations. Micro-macro follows only the correction, with positive and negative weights. CX then only absorbs, which makes histories short: 3.3 and 11 times less time per particle (Table 2) [P].
- It does **not** converge to the kinetic answer: Maxwellian fluid part (eq 14), corrections left out at the boundaries (eq 19) because of noise. Result: within 30 % (section 5) [P].
- GSIS keeps the full f and returns the kinetic answer, but the full kinetic problem has to be solved every round. (Newer: a split per particle without iteration, 1D only, about 10 % error, 2606.23368 [P].)

## 4. The three couplings
### a. In space: AFN for atoms, our model for D2
- B2.5 has no D2, so AFN and our model **cannot be joined directly**. EIRENE stays in between, for the molecules and for the empty space between plasma grid and gates.
- Chain: fluid atoms leave the plasma grid -> EIRENE atoms -> wall: fast reflection, or absorbed and released as D2 -> D2 to our model (first wall hit, or gate) -> returning D2 as source in EIRENE -> dissociation -> atoms to AFN or EIRENE.
- **How atoms become D2:** only at a wall. EIRENE's reflection model does it; our model gets the released D2 per panel (`released=`). At an open gate nothing converts.
- To exchange: what 2026-12-24-coupling-to-eirene.md already plans. AFN adds nothing to that interface, it only replaces atom histories in the plasma.
- *Physics:* sound. Weak points: truncated Maxwellian for atoms leaving the plasma, no D-D2 collisions below the gates. *Work:* small on top of the EIRENE coupling, plus the set-up of a hybrid case. No code change expected, not tested.

### b. In models: GSIS with the AFN equations
- **The plasma changes the kinetic equation.** Atoms relax to the *ion* Maxwellian, which is known: `v.grad f = nu_cx (n M_ion - f) - nu_ion f + S`. The equation is linear and only the density n is unknown.
- **Only particles are conserved in a CX collision** (within the atoms). Momentum and energy go to the ions. So the fluid limit is drift + pressure diffusion, not Navier-Stokes [I; Hilbert expansion in 2302.05768, abstract, and 2606.23368 density equation].
- **So plain acceleration needs one scalar diffusion equation**, as in neutron transport [I]. Momentum and energy equations improve AFN as a stand-alone model.
- For AFN as the fluid part of full GSIS, still missing: all three momentum components or correction terms in the pressure diffusion, the separate energy equation, HoT terms in momentum and heat flux, and wall fluxes that match the kinetic ones.
- Wen et al. did it with full Navier-Stokes + CX sources: 2114 -> 79 iterations at Kn 0.001, 189 -> 43 at Kn 0.1 (gsis.md). No molecules, frozen plasma.
- *With EIRENE as kinetic solver:* CX with a given plasma needs no iteration, each history is complete. The problem there is long histories and noise, which micro-macro and condensation address, not GSIS [I].
- *With a deterministic solver:* a new D-atom model beside EIRENE. *Without changing SOLPS-ITER:* not possible, I found no input for such terms in the atom equations.

### c. Fluid D2 in the dense part, kinetic elsewhere
- Published form: adaptive GSIS, kinetic only where local Kn > 0.01 (2501.02245) [abstract].
- Our numbers: fluid with slip against kinetic, pumped fraction -12 / -6 / -2 / -1 % at Kn 1 / 0.5 / 0.25 / 0.1, in 1-5 s. The kinetic model needs 2-3 s there. **Nothing to gain in 2D**, and an interface to maintain. Might change in 3D, where storing f is the problem. Independent of SOLPS-ITER.

## 5. Is AFN the right partner?
- **In the plasma: yes**, CX with ions dominates there. **Below the gates: no.** No ions, so no CX. The gas is mostly D2, which AFN does not have. The fluid limit is Navier-Stokes with slip.
- AFN does have a switch for such regions: `b2tqna_afn_vnn`, **default 1**, adds a neutral-neutral rate to nu. The documentation calls it an "ad-hoc model ... where plasma density is extremely low and CX effectively absent (e.g. below dome ...)" (`B/documentation/b2cdci.F` 2742-2748) [S].
- **Why that cannot replace our model** [I]: collisions between equal molecules conserve momentum, so they do not brake the flow. They only pass momentum on to the walls (viscosity). As a brake in the diffusion law they give the wrong trend:
  - flow through a channel of width h for a given pressure drop: viscous / diffusive = `(h / mfp)^2 / 6` (no slip, mfp = sqrt(2T/m)/nu);
  - equal near Kn 0.4, but diffusion gives **17 times too little flow at Kn 0.1**, 67 times at 0.05. With wall slip, left out here, about 27 and 88 times, equal near Kn 1-1.5 (reviewer's estimate). Denser gas flows worse in AFN, better in reality.
- KU Leuven has newer work on AFN with neutral-neutral collisions (Hilbert expansion, ITER tungsten case, approximate molecules; slides Nov/Dec 2024) [search snippet only, site did not answer]. It could change this verdict.
- UEDGE has fluid molecules (in plasma, not in an empty sub-divertor), within about 20 % of EIRENE in one test with absorbing boundaries (Holm et al. 2021) [snippet].
- **Right fluid partner below the gates:** Navier-Stokes with slip for D2, which we have (`collisions/fluid.py`).

## 6. Recommendation
**First** (no new method)
1. Finish the D2 coupling to EIRENE as planned. It is needed for coupling a anyway.
2. From an existing run, find how EIRENE's time splits over atoms in the plasma, molecules, and neutrals in the sub-divertor. Reading only. This decides whether AFN is worth anything here.
3. Ask the KU Leuven AFN group for the slides below, and whether the micro-macro version still exists.

**Later:** if atoms in the plasma dominate the time, one spatial hybrid run at high density (run8) beside its kinetic twin. Needs a job, so ask first.
Optional: our fluid step to speed up EIRENE's neutral-neutral BGK iteration, first tested outside EIRENE with added noise.

**Not:** full GSIS for D2 in 2D, coupling c, AFN below the gates, GSIS inside SOLPS-ITER.

**Early signs that it does not work**
- a: molecules and sub-divertor take most of the time; or the D flux at the gates differs between hybrid and kinetic run by as much as the 15-40 % collision effect we want to see.
- b: in a 1D slab with frozen plasma one diffusion equation does as well as AFN + HoT, or the noise in the HoT exceeds the HoT.
- c: already the case, no gain in time.

## 7. Uncertain
- Whether AFN + spatial hybrid runs on our grid and version: only read in the source. None of our `b2mn.dat` files under `JT60SA_narrow_Donly` has an AFN switch.
- The factor (h/mfp)^2/6 is a channel estimate, not an AFN run. CX mfp values assume 3 eV atoms; hotter atoms have longer ones.
- The equivalence in section 1 was checked for a linear 1D problem only. Boundary treatment and non-linear steps do differ.

## 8. Sources
**Read in full or nearly:** Horsten et al., Contrib. Plasma Phys. 62 (2022) e202100188 (micro-macro + spatial); 2411.08575 (method and 1D results); Van Uytven et al., EPS 2021, O5.J505; Horsten et al., EPS 2016, P2.053; 2407.06818 (method, conclusions).
**In parts:** Horsten et al., Nucl. Mater. Energy 27 (2021) 100969; 2606.23368 (introduction, fluid model, conclusion); 2410.00678 (conclusions); 2004.10530 (algorithm); Docherty et al., Int. J. Heat Mass Transfer 98 (2016) 712; AFN boundary condition manual; solps.tex.
**Abstract only:** 1201.2222, 1201.2223, 2209.07733, 2302.05768, 2407.10936, 2408.08219, 2501.02245, 2503.10478, 2511.19061 (+ parts of the text).
**Snippet only:** Joseph et al., Nucl. Mater. Energy 12 (2017) 813; Holm et al., Nucl. Mater. Energy (2021) 100982; the KU Leuven slides.

**Wanted, in this order**
1. W. Dekeyser, "AFN ITER", 21 Nov 2024 (indico.euro-fusion.org, event 3178, contribution 13408), and "TSVV5 Progress KUL", 13 Dec 2024 (event 3420, contribution 14094): AFN with neutral-neutral collisions.
2. W. Van Uytven, PhD thesis KU Leuven 2023, "Development of fluid and hybrid fluid-kinetic atom models for plasma boundary simulations ...": all versions in one place.
3. N. Horsten, G. Samaey, M. Baelmans, J. Comput. Phys. 409 (2020) 109308: micro-macro, which terms are neglected (10.1016/j.jcp.2020.109308; open copy at lirias gave 404).
4. W. Van Uytven et al., Nucl. Fusion 62 (2022) 086023 (validity of AFN, ITER); N. Horsten et al., Nucl. Fusion 57 (2017) 116043 (derivation of the AFN equations).
