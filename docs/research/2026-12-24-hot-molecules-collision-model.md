# Hot D2 in cold D2: which collision model? (2026-12-25)

**[P]** read in the paper, **[S]** abstract or search snippet only, **[R]** own run, **[E]** own estimate or own reading of equations, **[N]** from our notes.
Own scripts: `/tmp/claude-2538070/hotgas/scripts/` (section 2: `slab.py`, `slab.c`, `gen.py`, `lev.py`, `box2.py`; section 1: `cross.py`, `visc.py`). New and unreviewed; /tmp is not kept.

## Answer
1. **The collision rate is not the main problem, the target is.** BGK sends a hot molecule *and the cold gas around it* to one Maxwellian at the mean temperature. In a real collision
   one hot molecule shares its energy with one cold one; the rest of the cold gas notices nothing. Shakhov and ES-BGK have one target too; a rate that depends on the speed does not repair it.
2. **"Hot molecules hardly collide" is true for JT-60SA over 45 mm, not for ITER and DEMO.** A 13 eV D2 flies about 0.7 m at 4e19 m^-3, but 12 mm at 10 Pa and 3 mm at 45 Pa (300 K).
3. **No published model was found that does exactly this** (hot group of the *same* gas, steady, deterministic, tested against DSMC). The parts are published.
4. **Candidate 1: energy groups.** Cold gas with Shakhov, plus about 8 groups of hotter molecules, each a factor 2 apart in temperature. In a slab the density error is 0.1-1.8 % where BGK has 7-37 %.
   Published idea (multigroup slowing down, pairwise collision terms), but **this combination is ours: the user has to agree.** Still weak in dense gas: energy to the wall up to 8 % low, pumped fraction up to 0.010 high.
5. **Candidate 2, published as it stands:** hot and cold as two "species" with pairwise targets. Good in thin gas (4 %), hardly better than BGK in dense gas (24 %).

## 1. Physics: how far does a hot D2 fly?
Source: Phelps 1990, Table 10, H2 on H2 at rest, energy of the moving molecule [P]. D2 has the same cross section at the same energy (same forces; classical) [E].

| Energy | Qm, Phelps [1e-20 m2] | Qm, own calculation | mean free path 1/(n Qm) at 1e19 / 1e20 / 1e21 | v / (n 4.505e-16) (EIRENE's BGK) at 1e20 | DSMC "vhs" of the audit at 1e20 |
|---|---|---|---|---|---|
| 0.1 eV | 19.8 | 20.0 | 0.51 / 0.051 / 0.005 m | 0.049 m | 0.039 m |
| 1 eV | 12.5 | 11.4 | 0.80 / 0.080 / 0.008 m | 0.15 m | 0.060 m |
| 13 eV | 3.4 | 4.3 | 2.9 / 0.29 / 0.029 m | 0.56 m | 0.098 m |
| 100 eV | 0.45 | 0.85 | 22 / 2.2 / 0.22 m | 1.5 m | 0.14 m |

- Phelps has data only from viscosity (up to 1100 K, about 0.3 eV) and above 1 keV. **Everything between 1 and 1000 eV is his interpolation** [P].
- Own calculation: classical scattering in the Silvera-Goldman H2-H2 potential (constants from memory) [R]. Its viscosity for D2 at 300 K is 13.2 uPa s (measured 12.6). Within 10 % of Phelps up to
  3 eV. Above about 2 eV it is an extrapolation as well. So: 13 eV known to about 25 %, 100 eV to a factor 2.
- **Rate constant v Qm: 8.7, 8.7 and 3.1e-16 m3/s at 1, 13 and 100 eV.** Our DSMC "maxwell" uses 9.0e-16 with isotropic scattering, at every speed: right for 1-13 eV, 3 times too high at 100 eV.
- **The DSMC "vhs" row of the audit (viscosity power law from 300 K) has 3 times too many collisions at 13 eV and 15 times at 100 eV.** At 20 000 K (about 3 eV) it is 1.6 times, so the 0.3071 there is somewhat too high for real D2.
- EIRENE's BGK rate is half of v Qm at 1-13 eV. That is normal for BGK (matched to viscosity, not to momentum loss).
- Other codes need care: hard spheres or VHS with a 300 K diameter have the same error. Use a table of the cross section.

**Inelastic collisions** (Phelps Table 10 [P]; energy loss per length from it [E]): energy lost to rotation and vibration together is about 5 % of the elastic loss at 10 eV and at 100 eV, dissociation again about 5 % at 100 eV
(fast H2 destroyed: 0.2e-20 m2; first entry at 18 eV). So the slowing down of the hot group is **elastic**. Two warnings: at 10 eV rotation is excited more often than momentum is lost (8.4 against 4.3e-20 m2), and
once the gas is thermal, rotation carries heat (that is the known heat conduction problem, separate from this one). For D2 the quanta are smaller, so the loss is not larger.

## 2. Tests of the models against DSMC [R]
**Slab.** Left open: 300 K gas and a hot group at 75 000 K (mean 13 eV in the flux) or 3000 K. Right: wall that pumps 30 % and returns the rest at 300 K. tau = 4.505e-16 n L / v0.
45 mm in JT-60SA is tau 0.7; at 10 Pa it is 44. DSMC written separately from `audit_dsmc.c`; with everything at 300 K, BGK and DSMC agree within 0.15 %. Values: pumped fraction / rms error of the density.

| Model | tau 0.65, 20 % hot | tau 3, 2.3 % | tau 5, 20 % | tau 20, 2.3 % | tau 3, 20 % at 3000 K |
|---|---|---|---|---|---|
| **DSMC** (+- 0.0002 to 0.0004) | 0.2974 | 0.2908 | 0.2964 | 0.2775 | 0.3030 |
| BGK | 0.3014 / 19 % | 0.2878 / 13 % | 0.3096 / 37 % | 0.2748 / 29 % | 0.3128 / 7 % |
| Shakhov | 0.2745 / 21 % | 0.2589 / 17 % | 0.2632 / 40 % | 0.2394 / 33 % | 0.3055 / 7 % |
| hot without collisions, cold Shakhov | 0.2977 / 1.6 % | 0.2908 / 1.2 % | 0.2955 / 29 % | 0.2864 / 37 % | 0.2959 / 12 % |
| two species, pairwise (cold: Shakhov) | 0.2950 / 3.8 % | 0.2870 / 3.7 % | 0.2857 / 23 % | 0.2668 / 24 % | 0.3104 / 7 % |
| groups by number of collisions (6) | 0.2974 / 0.2 % | 0.2902 / 0.6 % | 0.2927 / 6 % | 0.2725 / 9 % | 0.2983 / 1.8 % |
| **energy groups, factor 2** | 0.2984 / 0.1 % | 0.2912 / 0.1 % | 0.3062 / 1.7 % | 0.2843 / 1.8 % | 0.3091 / 1.7 % |

Temperature error (rms) of the energy groups: 1.5 / 1.0 / 5.9 / 3.6 / 3.5 %, BGK 34 / 22 / 79 / 50 / 10 %. Energy to the wall: -0.3 / -2 / -2.4 / -8 / -4 %. Columns 2 and 4 use Phelps's cross section, the rest Maxwell molecules.

- **The audit's finding is confirmed with a second, separately written DSMC**: BGK far off, Shakhov pumps far too little.
- In columns 1, 3 and 5 the real collision rate does not depend on speed, and BGK still fails. **So a speed-dependent rate cannot be the cure.**
- **BGK's pumped fraction is partly right by luck**: at tau 20 it is off by 0.003 with a density 29 % off. Do not judge a model on the pumped fraction alone.
- 2.3 % is about the hot share of all D2 below the gates in the JT-60SA input used in the audit (20 % of the D2 through the gates, which is 12 % of all D2 set free there) [N, E].
- Factor 1.4 between the groups instead of 2 at tau 5: density 1.1 % instead of 1.7 %, but pumped still 0.3041: most of the error in the pumped fraction is the model, not resolution. Factor 4 is too coarse (density 7-11 % at tau 5 and 20).
- Mesh and velocity grid (all but the energy groups), DSMC cells and step were refined at tau 5: density changes under 0.3 %. Energy groups conserve particles and energy across the slab to 4 digits.

**Uniform gas**, 1 % at 75 000 K in 300 K gas, mean speed (= flux to a wall) against DSMC after 0.6 / 2 / 6 collisions per hot molecule: BGK +14 / +28 / +21 %, two species +3 / +15 / +19 %,
groups by collisions +1.0 / +3.6 / +5.9 %, **energy groups +0.1 / -0.3 / -2.1 %**. With 5 and 20 % hot (after 2 and 4 collisions): energy groups within 2.4 %.

## 3. Models from the literature
| Model | Source | What it does | For our problem |
|---|---|---|---|
| Collided / uncollided splitting | Shin, Hauck, McClarren, [arXiv 2306.11244](https://arxiv.org/abs/2306.11244) [P] | same BGK equation written as two; collided part on a coarse velocity model (there: Euler). In 1D, against the full BGK | **Changes the cost, not the physics.** No help alone |
| Mixture BGK, one common target | Andries, Aoki, Perthame 2002 [S] | one target per species | for equal molecules it falls back to plain BGK [E]: no help |
| **Mixture BGK, one target per pair** | Bobylev et al. 2018, [doi 10.3934/krm.2018054](https://doi.org/10.3934/krm.2018054), equations read in [2505.19735](https://arxiv.org/abs/2505.19735) [P]; review [2203.15284](https://arxiv.org/abs/2203.15284) [P] | target of the pair has the momentum and energy that Boltzmann exchanges; H-theorem; momentum cross section goes in at the mean relative speed | **candidate 2**; the pairwise structure is used in 1. In these papers no DSMC test seen |
| Mixed Boltzmann-BGK | Bisi, Groppi, Lucchin, Martalo 2024, doi 10.3934/krm.2023037 [S]; 2505.19735 [P] | Boltzmann for some pairs, BGK for others | hot-cold exact, cold-cold BGK: closest published idea. Kernel is costly: good referee |
| BGK with speed-dependent rate | [Mieussens & Struchtrup 2004](https://engr.uvic.ca/~struchtr/2004PoF_BGK.pdf) [P] | rate a function of speed, right Prandtl number | own conclusion: not accurate at large Kn and in shocks; ES-BGK best overall and cheapest |
| nu-model | Yuan & Wu 2022, [arXiv 2201.10140](https://arxiv.org/abs/2201.10140) [P] | Shakhov-type target, rate from the Boltzmann loss term; good for shocks and thermal creep | rate formula is "half-empirical", set on shock waves: against our rule. Still one target |
| Mixture with speed-dependent rate | Haack et al. 2021, [PMC8549943](https://pmc.ncbi.nlm.nih.gov/articles/PMC8549943/) [P, by a reading tool] | per pair, from the momentum cross section | no numerical test in the paper; costly target |
| ES-BGK, unified ES/Shakhov | Holway; Chen, Xu, Cai [1304.0865](https://arxiv.org/abs/1304.0865) [S] | one target with anisotropic temperature | repairs heat conduction, same fault as BGK here [E] |
| Fokker-Planck | judged in 2201.10140 [P] | many small deflections | wrong picture: an average collision takes half of the energy [E]. No clear gain over BGK types at larger Kn [P] |
| Multigroup linear Boltzmann | Stamnes, Lie-Svendsen, Rees 1991, [NTRS 19920033196](https://ntrs.nasa.gov/citations/19920033196) [S: abstract] | energy groups, each a one-speed radiation problem; made for suprathermal particles slowing down in a warm gas | **basis of candidate 1**: right physics for the hot part; there the background is fixed, slab only |
| Hot atoms in H2 | Panarese & Longo, [arXiv 1109.4763](https://arxiv.org/abs/1109.4763) [P] | test particle Monte Carlo with the target's thermal motion | same physics, but noise |
| Expansion by number of collisions, closed with a Maxwellian | Wild 1951 [S]; Gabetta, Pareschi, Toscani 1997 [S]; Trazzi, Pareschi, Wennberg, [arXiv 1009.2768](https://arxiv.org/abs/1009.2768) [P] | Boltzmann solution as a sum over collision trees; high orders replaced by the Maxwellian. Tested against DSMC for a shock [P] | basis of "groups by number of collisions" in section 2; less accurate than energy groups |
| Full Boltzmann, fast spectral | cost M^2 N^3 log N per cell [P, 2201.10140] | reference quality | even grid from 300 K to 13 eV needs about 250 points per direction, 1.6e7 per cell [E]: impossible here |
| DSMC bulk + discrete velocity tail | Oblapenko et al. 2020, [OSTI 1601261](https://www.osti.gov/servlets/purl/1601261) [P: introduction] | names "a high-velocity beam colliding with a cold gas" as hard for DSMC | noise; only 0D tests |

## 4. Fusion literature
- **[arXiv 2606.29800](https://arxiv.org/abs/2606.29800)** (Moscheni et al. 2026) [P]: SPARTA for D *atoms* and He in a simple private flux region. No case-by-case comparison with EIRENE, only "consistent" profiles.
  It says of EIRENE's BGK: the model error "is presently not quantified". Useful as evidence that the question is open.
- **Varoutis et al. 2017**, JET sub-divertor, DIVGAS against EIRENE, doi 10.1016/j.fusengdes.2017.05.108 [S]: EIRENE about 5 % low between parallel plates; non-isothermal flow, free molecular to transitional.
  Snippets say a linear BGK cannot have both viscosity and heat conduction right. The numbers for JET itself were not seen: two downloads failed.
- **Kotov / Kukushkin 2004**, [IAEA IT/P3-24](https://www-pub.iaea.org/MTCD/Meetings/PDFplus/fusion-20-preprints/IT_P3-24.pdf) [P]: BGK in EIRENE, rate from measured viscosity, "incorrect Prandtl number", heat conduction too low.
  Collisions raise the pressure below the dome mainly because atoms *heat* the molecules. That is exactly the hot-cold exchange that BGK handles badly [E].
- No fusion paper found that treats hot and thermal D2 as separate groups with collisions between them.

## 5. Recommendation
**Step 0, almost free:** hot inflow without collisions + Shakhov for the rest: two runs that dvm.py can nearly do now (first flight of the hot part, its wall hits as `released`). Valid while the path of the hot
molecules is much longer than the room (JT-60SA: roughly). It is the thin limit of both candidates and a check on them. Not valid for ITER or DEMO.

**Candidate 1: energy groups with real pair collisions.** Group 0 = cold gas with its own Shakhov term; groups k = 1..8 at 300 K x 2^k up to the hottest inflow.
- Each group: `v.grad f_k = S_k - f_k sum_j K_kj n_j`. Every pair of groups i, j collides `K_ij n_i n_j` times, with `K = g Qm(g)` at the mean relative speed (eq. 16 of 2505.19735), from the cross section table.
- Products: spread evenly in temperature between T_i and T_j + m |u_i - u_j|^2 / (3 k), at the mean velocity of the two; then divided over the two nearest groups so that number, momentum and energy are exact. S_k = one Maxwellian.
  For Maxwell molecules without drift the even spread is the *exact* Boltzmann result for two Maxwellians [E, from the Fourier form of Bobylev; checked in the uniform gas test]. Scattering is taken isotropic.
- No fitted number: the factor between the groups is a resolution. Whatever hits a wall comes back in group 0. No hot gas: exactly today's model.
- **dvm.py:** products are never hotter than the hotter partner, so the groups are solved from hot to cold in one pass, then group 0. A group sweep is today's BGK sweep: `sig` = its loss rate, source moments = products / loss rate.
  Only group 0 needs a source of two Maxwellians (small change in `dgsweep.c`). New unknowns: density, flow and temperature of each group (4 per corner, 8 groups), or a fixed-point loop around the present Newton.
  Inflow goes to the nearest groups, so a measured spectrum fits in. Each group can have its own short speed grid: the cold gas no longer pays for the 900 eV tail.
- **Preconditioner:** stays for group 0, which holds 74-99 % of the molecules. Molecules that move between the groups are not in it. In the slab plain iteration needed 1.0 to 2.6 times as many rounds as Shakhov; GMRES in 2D is untested.
- **Cost:** about 9 sweeps instead of 1 per round. Guess: 10 s to 2 min at 15 mm [E].
- **Weak:** heat flux in dense gas (energy to the wall 2-8 % low): the products forget that the faster one flies more forward. Kosuge 2009 (paper 6) matches these moments for mixtures. A quick try of that
  kind on the groups by collisions did not help, so get the paper first, do not tinker.

**Candidate 2: two species with pairwise targets** (published). `u* = (u_c + u_h)/2`, `T* = (T_c + T_h)/2 + m |u_c - u_h|^2 / (12 k)` (eqs. 14-15 for equal masses). One extra sweep, unknowns of a second gas, same preconditioner.
Only for thin gas (tau up to about 1). Its error is understood: a cold molecule that was hit heats the whole cold gas in its next collision. Our advice: not worth building, step 0 does better there.

**One test each, not JT-60SA** (reference: DSMC with the cross section table, itself first checked with a public code such as SPARTA):
- *Candidate 1:* the slab and uniform gas above, tau 0.3 to 50, 2-20 % hot, 3000 to 75 000 K. Pass: density within 2 %, pumped fraction within 0.003, energy to the wall within 3 %, mean speed within 2 %.
  Now: density passes in all five; the pumped fraction fails in the last three (+0.006 to +0.010), the energy in the last two. **So it does not pass yet for ITER-like density.** Then the same in 2D: hot jet into a square box.
- *Candidate 2 and step 0:* same slab, tau 0.1 to 1, density within 2 %. Now: step 0 passes, candidate 2 does not (3.8 %).
- *Must not get worse:* no hot gas gives today's numbers; heat between plates (300 / 1000 K) and the published channel benchmarks.

## 6. Uncertain
Cross section 1-100 eV (25 % to a factor 2); real scattering is more forward than assumed (only Qm is used); slab only, hot spectrum = one Maxwellian; all DSMC here unreviewed; tau above 20 not run;
literature search of about an hour: "not published" means "not found".

## 7. Papers to get through the university
1. Bobylev, Bisi, Groppi, Spiga, Potapenko, Kinet. Relat. Models 11 (2018) 1377 (pairwise BGK).  2. Bisi, Groppi, Lucchin, Martalo, Kinet. Relat. Models 17 (2024) 674 (mixed Boltzmann-BGK).
3. Varoutis et al., Fusion Eng. Des. 121 (2017) 13 (DIVGAS against EIRENE).  4. Stamnes, Lie-Svendsen, Rees, Planet. Space Sci. (1991), doi 10.1016/0032-0633(91)90022-3 (suprathermal particles).
5. Gabetta, Pareschi, Toscani, SIAM J. Numer. Anal. 34 (1997) 2168 (expansion closed with a Maxwellian).  6. Kosuge, Eur. J. Mech. B/Fluids 28 (2009) 170 (mixture model with stress and heat flux, compared with Boltzmann).  7. Phelps erratum, J. Phys. Chem. Ref. Data 20 (1991) 1339: **check whether it touches Table 10**.
8. Silvera & Goldman, J. Chem. Phys. 69 (1978) 4209, and measurements of H2-H2 scattering at 1-100 eV if they exist.  9. Andries, Aoki, Perthame, J. Stat. Phys. 106 (2002) 993.

## Review (2026-12-25)
- slab.c agrees with the reviewer's own DSMC (one case, 1.3 sigma). Silvera-Goldman constants confirmed (arXiv 1306.4332).
- **The columns with "phelps" are for a cold gas that is 29 % too viscous** (table held constant below 0.1 eV, momentum cross section taken as isotropic). Model against DSMC stays fair (same rate in both), the absolute values are not real D2.
- The scripts still read /tmp/claude-2538070/hotgas; the paths must be changed before they run from here. The 2D comparison is hot_dsmc.py, which runs from the repository alone.
