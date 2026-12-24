# Micro-macro and advanced fluid neutrals (AFN): what to take from them (2026-12-24)
Research only: no project code changed, nothing run in SOLPS. Marks: **[read]** text read (in full unless "parts"), **[code]** source code or its manual,
**[abstract]**, **[snippet]** search result only, **[own]** own reasoning, **[own test]** own 1D scratch calculation. Companion: `2026-12-24-atoms-methods.md`.

## Answers
1. **What micro-macro is.** One fluid equation carries the atom density. A kinetic equation computes only the correction to that fluid. They are solved in turn until they agree. In principle the answer is the full kinetic one; the fluid only makes it cheaper.
2. **For D atoms on a fixed plasma it needs no GSIS.** With complete corrections, micro-macro with one density equation gives the same iterates as diffusion acceleration (DSA) in our test. GSIS is the same idea with a full Navier-Stokes fluid, and that is needed for D2-D2 collisions, not for charge exchange (CX).
3. **Take:** the scalar pressure-diffusion equation as helper of a deterministic solver, and the wall flux in that equation. **Leave:** weighted particles, the projection step, shortened wall terms, and the claim "Kn < 0.1, so a fluid is enough".
4. **How much it helps:** GMRES alone is enough down to CX Kn of about 0.1. The diffusion step pays off for cold dense plasma (below about 3 eV and Kn below about 0.03).
5. **In our source:** AFN and the hybrid with condensation are there, by input only. Micro-macro is in no branch we have. An unfinished fluid D2 model is on an ITER branch, without D2-D2 collisions.

## 1. Notation
`nu_cx = n_i K_cx`, `nu_ion = n_e K_i`, `nu = nu_cx + nu_ion`, `c = nu_cx/nu`, `M_i` = Maxwellian of the ions (moving with them, integral 1), `n` = atom density.

    kinetic, fixed plasma:   v.grad f + nu f = nu_cx n M_i + S            n = integral of f

Linear, and the only unknown in the collision term is `n`. Everything below follows from that.

## 2. Micro-macro as published (Horsten, Samaey, Baelmans, JCP 409 (2020) 109308) [read]
**Split:** `f = f_f + f_k`. `f_f` is a Maxwellian that holds all particles and all momentum, so `integral f_k = 0` and `integral v f_k = 0`.
`f_k` is therefore negative somewhere. These are not "fluid atoms" and "kinetic atoms", and no switch criterion is needed.

    micro:   v.grad f_k + nu f_k = -v.grad f_f + S(f_f)                  (no CX source left: integral f_k = 0)
    macro:   div(Gamma) = n_i n_e K_r - n n_e K_i
             Gamma = n_eq V_i - D_p grad(p_f) - D_p grad(p_k) - D_p div(Pi_k)
             D_p = 1/(m nu),   n_eq = (n_i n_e K_r + n n_i K_cx)/nu

- **Exchange:** macro gives `n`, `V`, `T` for `f_f`. Micro gives back pressure `p_k`, stress `Pi_k`, heat flux `q_k` and the wall flux `Gamma_k`.
- **Three macro models:** (1) the diffusion equation above; (2) plus parallel momentum, viscosity `p/(n_i K_cx)`; (3) plus atom energy, conduction `5 n T/(2 m n_i K_cx)`.
- **Walls and targets:** `f(v)(v.nu) = -integral R(v'->v) (R_i f_i + R_n f)(v'.nu) dv'`, split the same way. The macro equation gets the reflected flux of ions and `f_f`, plus the correction from `f_k`. The micro part reflects only `f_k`.
- **Why less noise:** Monte Carlo then samples only the small correction, not the density itself. Particles have positive and negative weights; a projection step restores the zero moments.
- **Convergence:** alternate until the residuals only fluctuate, then average over iterations.
- **Collisions between neutrals** fit in the same way (they too become absorption in the micro equation), but were not implemented (Horsten 2022, section 3.4).

| Shown for | Gain in CPU time | Accuracy |
|---|---|---|
| Slab 0.5 x 0.1 m, fixed high-recycling plasma, up to 1e20 m-3, 5-20 eV, own code (JCP 2020) [read] | equal noise; particle / parallel momentum / ion energy source. Model 1: 1.1 / 0.3 / 0.9; 2: 1.4 / 5.8 / 2.0; 3: 5.3 / 27.6 / 23.9 | model 3 keeps a large error in ion energy; pure fluid about 30 % off for detached ITER (cited there) |
| Same type of slab inside SOLPS-ITER (CPP 60 (2020) e201900132) [read] | 1.7 / 4.9 / 0.3, electron energy 1.9 | assumed Maxwellian `f_f` dominates |
| JET L-mode 81472, coupled, kinetic molecules (CPP 62 (2022) e202100188) [read] | equal particle number: 3.3x at core density 2e19, 11x at 4e19; spatial hybrids 1-2x | differences up to about 30 % |
| Review (Borodin, NF 62 (2022) 086051) [read, parts] | about 5-10x | "modelling error can be completely removed"; + and - weights cancel badly in thin regions |

- **The 30 % is not a property of the method.** It comes from choices: `f_f` instead of `f` at the walls (because of sampling bias), a simplified CX term, and separate discretisations.
- **The gain depends on how good the fluid is.** A poor macro model can make it slower than plain Monte Carlo (0.3x above).
- The SOLPS version loaded the fluid neutrals as extra background in EIRENE, so **EIRENE had to be changed**.
- KU Leuven's more recent papers follow another line, KDMC (particles take diffusion steps): arXiv 2509.19140, 2509.03942, 2512.23580 [abstract], 2606.23368 (1D, 500x or more, about 10 % error) [read, parts].

## 3. AFN and hybrids
**Equations** [read; code]: the macro equations above without the `_k` terms. Across the field: pressure diffusion plus drift. Along the field: momentum with viscosity `p/nu`. The atom temperature is either `T_i` or has its own equation.

**Walls** [code: `doc/AFN_BCs_documentation/LaTeX_source_code/theory.tex`]: ions arrive as a cut Maxwellian plus sheath. Atoms arrive either as a diffusion distribution or as a cut drifting Maxwellian. Both are folded with TRIM; the rest returns as 2-3 eV atoms with a cosine distribution. All error in this condition comes from the assumed arriving distribution.

| Test | Result |
|---|---|
| C-Mod, atoms only (NME 33 (2022) 101247) [read] | 5-30 % near the strike point. Kn below 0.01 strict, below 0.1 good, 0.1-1 clear differences, above 1 not valid |
| ITER shape, atoms only, no voids (NF 62 (2022) 086023) [read through a summary] | good with Be except at the lowest density; worse with W; up to about a factor 2 at medium density. "Hybrids are needed" |
| JET-ILW (Horsten 2022, OSTI 1985354) [read, parts] | pure fluid: more than a factor 2 off at low recycling, up to 50 % at high recycling. Hybrid: a few % and up to 20 % |
| ITER hybrid with molecules (CPP 2022, "Advanced spatially hybrid") [read] | peak values 5-20 % off (Kn_t = 1), 10-30 % (Kn_t = 10), poor at 100. Speed-up 3-6x with molecules; 12x / 74x / 127x with atoms only |

- **Spatial hybrid:** kinetic in the thin parts, fluid at the dense targets. **Condensation:** after each CX an atom joins the fluid if its path divided by L (0.1 m) is below `Kn_t`. The way back (evaporation) is missing.
- The first few flights carry what is not Maxwellian, so `Kn_t` = 1-10 still works [read].
- **Molecules limit the gain.** Fluid D2 and better treatment of voids were still open in November 2024; collisions between neutrals and "AFN with molecules at target" appear in KU Leuven slides of 2024-2025 [snippet].

## 4. Side by side
All methods do one kinetic flight, then solve a fluid balance that uses what the flight measured [own summary; sources below].

| | Micro-macro | DSA | Second moment / quasi-diffusion (VEF, HOLO) | GSIS |
|---|---|---|---|---|
| Fluid unknowns | density (+ momentum, energy) | error in the density | density | density, velocity, temperature |
| Kinetic correction | added: `p_k`, `Pi_k`, `q_k` | none, works on the difference | added stress, or factor `P/n` | added stress and heat flux |
| Kinetic solver | Monte Carlo, + and - weights | deterministic | either | deterministic |
| Converged answer | kinetic, if all terms are kept | exactly the kinetic one | kinetic, up to discretisation | kinetic, up to discretisation |
| Weak point | noise and cancellation where thin | both parts must be discretised alike | wall terms; factor can become unstable | cost; needed only if momentum and energy are conserved |

- **Same thing in formulas:** let `n*` be the density after one flight. DSA solves `-div(D grad d) + nu_ion d = nu_cx (n* - n_old)` with `D = T/(m nu)`, then `n = n* + d`. Writing model 1 with all corrections as a difference gives this equation [own derivation].
- **Support:** the second moment method is quasi-diffusion linearised (Olivier & Haut, arXiv 2304.07386) [read, passages], and equals a known form of DSA (arXiv 2409.06162) [abstract].
- **What disappears with a deterministic solver** [own]: noise, cancelling weights, projection, sampling bias, and the influence of the exact form of `f_f`. What stays: equal discretisation of both parts, wall terms, ray effects.

**1D test** [own test]: slab 0.1 m, uniform plasma, 3 eV wall atoms, 98 % returned by the wall, EIRENE's rates. Micro-macro with all terms and DSA gave **identical iterates (difference 8e-14, checked at 5 eV, 1e20)** and equal flight counts in all 18 cases. Flights needed for 1e-6:

| T, n | CX Kn | Plain | + diffusion | GMRES | GMRES + diffusion | Fluid only: density error |
|---|---|---|---|---|---|---|
| 1 eV, 1e19 | 1.1 | 45 | 18 | 8 | 8 | 0.45 |
| 1 eV, 1e20 | 0.11 | 1019 | 18 | 19 | 10 | 0.13 |
| 1 eV, 1e21 | 0.011 | about 1e5 | 12 | 79 | 10 | 0.11 |
| 2 eV, 1e21 | 0.012 | 1610 | 11 | 63 | 9 | 0.05 |
| 5 eV, 1e21 | 0.01 | 63 | 10 | 16 | 8 | 0.11 |
| 30 eV, 1e20 | 0.08 | 21 | 16 | 10 | 7 | 0.61 |

- **A small Kn is not enough for a fluid.** `nu_cx` must also be much larger than `nu_ion`. At 10-30 eV the fluid is 0.3-0.6 off even at Kn 0.006-0.09, because wall atoms are ionised after one or two collisions.
- **Cheap alternative:** 1 / 4 kinetic flights, then the fluid: 0.02-0.17 / 0.01-0.11 off in density (worst at 1 eV, 1e21, where more flights hardly help). The companion note finds 37 % and 12 % off in ionisation for a detached profile (one and three rounds of a similar scheme), so solving to the end is safer.
- Leaving out the wall correction, as an imitation of the published version, gave errors of 0.005-0.4 up to 10 eV, and useless answers at 30 eV below 1e21.
- Limits: 1D, uniform plasma, density only, `T_i = T_e`. The companion's test, with another setup, points the same way.

## 5. What to reuse
| Idea | Regime | Gain | Effort | Eirene unchanged? | Judgement [own] |
|---|---|---|---|---|---|
| (a) Diffusion equation (AFN model 1) as helper in GMRES for a deterministic atom solver | all; pays off below 3 eV and Kn 0.03 | up to 8x fewer flights | small; simpler than our `collisions/synthetic.py` | yes, a solver beside EIRENE on a fixed plasma | **take** |
| (b) AFN wall tables of B2.5 | wall law of the diffusion equation; check of our mean reflection | consistent wall | small | yes | **only there**; the kinetic part should use EIRENE's TRIM tables directly |
| (c) AFN + hybrid + condensation as it is | dense parts, one hydrogen isotope | 3-6x expected with molecules | input only; not tried on our grid | **yes** | **try before building our own** |
| (d) Split: D near the plasma, D2 below the gates | - | - | - | - | **not as micro-macro**, see below |

**About (b).** `B2.5/Database/trim.data/refl.data/d*.fnn.coarse` holds wall integrals for 11 Mach numbers, 134 temperatures and 7 sheath potentials [code]. Mean reflection of a Maxwellian on W: 0.53 / 0.70 / 0.82 / 0.82 at 0.5 / 1 / 3 / 10 eV; on C 0.11 / 0.26 / 0.51 / 0.56 [own test]. The uncertain binding energy below 10 eV applies here too.

**About (d).** Micro-macro splits one distribution at every place; it does not split space or species. Below the gates there is no CX, and D2-D2 collisions conserve momentum and energy, so the helper there must be the full fluid (GSIS type), as we already have. Keep D and D2 as separate species that exchange at walls, by break-up, and in ITER/DEMO also by D-D2 collisions.

**Do not take:** micro-macro inside EIRENE (source changes), a Maxwellian fluid with its own energy equation as the final answer, or the B2.5 fluid D2 branch for the space below the gates.

## 6. Regimes of real machines
Kn values from the companion note (CX, on 0.1 m); the last two columns are my reading [own].

| Machine | CX Kn near target | Fluid alone | Deterministic solver |
|---|---|---|---|
| ITER, SPARC, detached | about 0.01 and up; 0.001-0.02 | reasonable in the cold dense part, wrong around it | **diffusion helper needed** |
| EU-DEMO | not found; expected like ITER | as ITER | helper needed (expected) |
| AUG, detached | 0.03-0.07 | 10-30 % at best | helper useful |
| JT-60SA, our runs | median 0.7 (run1) to 0.01 (run10) | no (run1), partly (run10) | GMRES for run1; helper for run10 |
| WEST; JET at low density | 0.12-0.17; not collected | no (JET: factor 2) | GMRES enough |
| Any machine, attached, above 10 eV | any | **no, also at small Kn** | GMRES enough, about 10-16 flights |
| Any machine, main chamber | about 1 and up | no | GMRES enough |

## 7. In the source tree [code]
| What | Where and how | State |
|---|---|---|
| AFN | `b2mn_afn` (default 0), `b2mn_tn_style` 0/1/2, `b2stbr_afn_bcs_use_coarse` | in our version |
| Collisions between neutrals in AFN | `b2tqna_afn_vnn` (default 1), `b2tqna_afn_vnn_ndiff` (0), in `src/transport/b2tqna.F` | in our version |
| Spatial hybrid | `b2mn_spatial_hybrid`, `use_auto_spatial_hyb`, `b2stbr_Kn_b1/b2`, `L_macro_AFN` (0.10 m) | in our version |
| Condensation | EIRENE input `NCOND`, `CONDENSE_FROM/TO`, negative `NGENA`; `eirmod_collide.F` 700-722 | in our version |
| First-flight model | B2.5, chords from each boundary face, then to the fluid (`solps.tex`) | in our version |
| Micro-macro | searched B2.5 and Eirene, all local and remote branches and commit messages | **not found** |
| Fluid D2 | `upstream/feature/fluid_molecules` in B2.5, switch `fluid_molecules`; Van Uytven, last commit 2026-09-17 | unfinished ("only works for small timesteps"), no D2-D2 collisions |

**Corrections to `2026-12-24-gsis-and-fluid-models.md`:** (i) "no fluid D2 in B2.5" holds only for our checkout; (ii) the JCP 2020 and later micro-macro papers are now read; (iii) the 30 % error of micro-macro comes from the implementation, not the principle.

## 8. Most uncertain
- Hybrid, condensation and fluid D2 were read, not run. KU Leuven slides: snippets only, the site does not answer.
- Flight counts are 1D. Stretched 2D cells can need more, and the diffusion step must match the DG discretisation.
- "As published" in the 1D test is my imitation. Reflection of slow atoms on W.
- No published timing of a deterministic atom solver against EIRENE at equal error. EPFL's KINDNES is the closest; a first benchmark reports good agreement [snippet].

## Papers and material wanted
- **Ask at KU Leuven:** does the micro-macro branch still exist (Horsten, Dekeyser)? Plans for fluid D2 (Van Uytven)?
- PhD theses of Van Uytven (2023) and Horsten. Slides: Dekeyser 21-11-2024; TSVV5 13-12-2024; AFN/hybrid summary August 2025 (indico.euro-fusion.org 3636, contr. 15330); KINDNES (same event, contr. 15323).
- Horsten, NF 57 (2017) 116043 (AFN derivation); Van Uytven 2024, discretisation error for EU-DEMO; Mortier, SIAM J. Sci. Comput. 2022 (KDMC).
- From memory, not looked up: Crestetto, Crouseilles, Lemou, Kinet. Relat. Models 5 (2012) 787; Adams & Larsen, Prog. Nucl. Energy 40 (2002) 3.

DOIs: 10.1016/j.jcp.2020.109308, 10.1002/ctpp.201900132, 10.1002/ctpp.202100188, 10.1088/1741-4326/ac3fe8, 10.1088/1741-4326/ac72b4.
Scratch: `/tmp/claude-2538070/s/451458567282/scratchpad/mm1d.py`, `mm1d.out`, `gm.py`.
