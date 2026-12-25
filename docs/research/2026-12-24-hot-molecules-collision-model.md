# Hot D2 in cold D2: which collision model? (2026-12-25)

**[P]** read in the paper, **[S]** abstract or search snippet only, **[R]** own run, **[E]** own estimate or own reading of equations, **[N]** from our notes.
Own scripts: `/tmp/claude-2538070/hotgas/scripts/` (`cross.py`, `visc.py`, `slab.py`, `slab.c`, `gen.py`, `gen2.py`). New and unreviewed.

## Answer
1. **The collision rate is not the main problem, the target is.** BGK sends a hot molecule *and the cold gas around it* to one Maxwellian at the mean temperature. In a real collision
   one hot molecule shares its energy with one cold one; the rest of the cold gas notices nothing. Shakhov and ES-BGK have one target too; a rate that depends on the speed does not repair it.
2. **"Hot molecules hardly collide" is true for JT-60SA over 45 mm, not for ITER and DEMO.** A 13 eV D2 flies about 0.7 m at 4e19 m^-3, but 12 mm at 10 Pa and 3 mm at 45 Pa (300 K).
3. **No published model was found that does exactly this** (hot group of the *same* gas, steady, deterministic, tested against DSMC). The parts are published.
4. **Candidate 1:** hot molecules as separate groups, by the number of collisions they had, each with a pairwise target. In a slab: density error 0.3-0.8 % where BGK has 13-19 %. **The combination is ours: the user has to agree.**
5. **Candidate 2, published as it stands:** hot and cold as two "species" with pairwise targets. Better than BGK everywhere, but 4 % off in thin gas and 25 % in dense gas with much hot gas.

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
- **The DSMC "vhs" row of the audit (viscosity power law from 300 K) has 3 times too many collisions at 13 eV and 15 times at 100 eV.** Its 0.3071 at 20 000 K is not "real D2".
- EIRENE's BGK rate is half of v Qm at 1-13 eV. That is normal for BGK (matched to viscosity, not to momentum loss).
- Other codes need care: hard spheres or VHS with a 300 K diameter have the same error. Use a table of the cross section.

**Inelastic collisions** (Phelps Table 10 [P]; energy loss per length from it [E]): energy lost to rotation and vibration together is about 5 % of the elastic loss at 10 eV and at 100 eV, dissociation again about 5 % at 100 eV
(fast H2 destroyed: 0.2e-20 m2; first entry at 18 eV). So the slowing down of the hot group is **elastic**. Two warnings: at 10 eV rotation is excited more often than momentum is lost (8.4 against 4.3e-20 m2), and
once the gas is thermal, rotation carries heat (that is the known heat conduction problem, separate from this one). For D2 the quanta are smaller, so the loss is not larger.

## 2. Test: gas and a hot group enter a slab [R]
Left open: 300 K gas and a hot group at 75 000 K (13 eV mean in the flux). Right: wall that pumps 30 % and returns the rest at 300 K. tau = 4.505e-16 n L / v0; JT-60SA has about 0.7 per 45 mm.
DSMC written separately from `audit_dsmc.c`. Check: all at 300 K, BGK and DSMC agree within 0.15 % in density. Finer cells, step and velocity grid change the DSMC and model values below by less than 0.2 %.
Values: pumped fraction / rms error of the density.

| Model | tau 0.65, hot 20 % | tau 3, hot 2.3 %, Phelps | tau 5, hot 20 % | hot group only 3000 K, tau 0.65, 20 % |
|---|---|---|---|---|
| **DSMC** | 0.2974 | 0.2908 | 0.2964 | 0.2984 |
| BGK | 0.3014 / 19 % | 0.2878 / 13 % | 0.3096 / 37 % | 0.3029 / 3.6 % |
| Shakhov | 0.2745 / 21 % | 0.2589 / 17 % | 0.2632 / 40 % | 0.2988 / 3.7 % |
| hot without collisions, cold Shakhov | 0.2977 / 1.6 % | 0.2908 / 1.2 % | 0.2955 / 29 % | 0.2977 / 2.6 % |
| two species, pairwise (Shakhov in the cold gas) | 0.2950 / 3.8 % | 0.2870 / 3.7 % | 0.2857 / 23 % | 0.2987 / 2.1 % |
| groups by collisions: 2 | 0.2971 / 1.3 % | 0.2890 / 2.1 % | 0.2883 / 17 % | 0.2973 / 1.4 % |
| groups by collisions: 4 | 0.2974 / 0.2 % | 0.2901 / 0.8 % | 0.2924 / 8 % | 0.2972 / 1.5 % |
| groups by collisions: 6 | 0.2974 / 0.2 % | 0.2902 / 0.6 % | 0.2927 / 6 % | 0.2971 / 1.4 % |

- **The audit's finding is confirmed with a second, separately written DSMC**: BGK too high, Shakhov far too low.
- In columns 1, 3 and 4 molecules are Maxwell molecules: their real collision rate does not depend on speed. BGK still fails by 19 %. **So a speed-dependent rate cannot be the cure.**
- 2.3 % is about the hot share of all D2 below the gates in the JT-60SA input used in the audit (20 % of the D2 through the gates, which is 12 % of all D2 set free there) [N, E].
- The 6 % left at tau 5 with 20 % hot: there the hot gas carries most of the pressure and hot-hot collisions count. Adding them with pairwise targets did not help (8 %). Open.
- The slab says nothing yet about angles, the real spectrum or 2D.

## 3. Models from the literature
| Model | Source | What it does | For our problem |
|---|---|---|---|
| Collided / uncollided splitting | Shin, Hauck, McClarren, [arXiv 2306.11244](https://arxiv.org/abs/2306.11244) [P] | same BGK equation written as two; collided part on a coarse velocity model (there: Euler). In 1D, against the full BGK | **Changes the cost, not the physics.** No help alone. The idea of the split is what candidate 1 uses |
| Mixture BGK, one common target | Andries, Aoki, Perthame 2002 [S] | one target per species | for equal molecules it falls back to plain BGK [E]: no help |
| **Mixture BGK, one target per pair** | Bobylev et al. 2018, [doi 10.3934/krm.2018054](https://doi.org/10.3934/krm.2018054), equations read in [2505.19735](https://arxiv.org/abs/2505.19735) [P]; review [2203.15284](https://arxiv.org/abs/2203.15284) [P] | target of the pair has the momentum and energy that Boltzmann exchanges; H-theorem; momentum cross section goes in at the mean relative speed | **candidate 2** and building block of 1. In these papers no DSMC test seen |
| Mixed Boltzmann-BGK | Bisi, Groppi, Lucchin, Martalo 2024, doi 10.3934/krm.2023037 [S]; 2505.19735 [P] | Boltzmann for some pairs, BGK for others | hot-cold exact, cold-cold BGK: closest published idea. Kernel is costly: good referee |
| BGK with speed-dependent rate | [Mieussens & Struchtrup 2004](https://engr.uvic.ca/~struchtr/2004PoF_BGK.pdf) [P] | rate a function of speed, right Prandtl number | own conclusion: not accurate at large Kn and in shocks; ES-BGK best overall and cheapest |
| nu-model | Yuan & Wu 2022, [arXiv 2201.10140](https://arxiv.org/abs/2201.10140) [P] | Shakhov-type target, rate from the Boltzmann loss term; good for shocks and thermal creep | rate formula is "half-empirical", set on shock waves: against our rule. Still one target |
| Mixture with speed-dependent rate | Haack et al. 2021, [PMC8549943](https://pmc.ncbi.nlm.nih.gov/articles/PMC8549943/) [P, by a reading tool] | per pair, from the momentum cross section | no numerical test in the paper; costly target |
| ES-BGK, unified ES/Shakhov | Holway; Chen, Xu, Cai [1304.0865](https://arxiv.org/abs/1304.0865) [S] | one target with anisotropic temperature | repairs heat conduction, same fault as BGK here [E] |
| Fokker-Planck | judged in 2201.10140 [P] | many small deflections | wrong picture: a head-on or average collision takes half of the energy [E]. No clear gain over BGK types at larger Kn [P] |
| Multigroup linear Boltzmann | Stamnes, Lie-Svendsen, Rees 1991, [NTRS 19920033196](https://ntrs.nasa.gov/citations/19920033196) [S: abstract] | energy groups, each a one-speed radiation problem; made for suprathermal particles slowing down in a warm gas | right physics for the hot part; background fixed; slab only. Good referee |
| Hot atoms in H2 | Panarese & Longo, [arXiv 1109.4763](https://arxiv.org/abs/1109.4763) [P] | test particle Monte Carlo with the target's thermal motion | same physics, but noise |
| Expansion by number of collisions, closed with a Maxwellian | Wild 1951 [S]; Gabetta, Pareschi, Toscani 1997 [S]; Trazzi, Pareschi, Wennberg, [arXiv 1009.2768](https://arxiv.org/abs/1009.2768) [P] | Boltzmann solution as a sum over collision trees; high orders replaced by the Maxwellian. Tested against DSMC for a shock [P] | **basis of candidate 1.** They use it for one time step, not for steady groups in space |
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

**Candidate 1: groups by number of collisions, pairwise targets.** For the cold gas c and groups h0 (just entered) to hG:
- `v.grad h0 = -K n_c h0`; `v.grad h(k+1) = 2 K n_c n_hk M(u*, T*) - K n_c h(k+1)`; the last gain goes into c; c loses `K n_hk c` and has its own Shakhov term. The factor 2: both partners move to the next group.
- `u* = (u_c + u_h)/2`, `T* = (T_c + T_h)/2 + m |u_c - u_h|^2 / (12 k)`: equations 14-15 of 2505.19735 for equal masses and isotropic scattering. `K = g Qm(g)` at the mean relative speed (their eq. 16), from the table.
- No fitted number. The number of groups is a resolution: increase until nothing changes (4-6 in the slab). Whatever hits a wall comes back as cold gas.
- **dvm.py:** the unknowns stay the same (moments of c, flux to the walls). Inside `once`: first G+1 sweeps for the groups, given c, then the sweep of c. `dgsweep.c` must accept a sum of Maxwellians as source and a loss rate
  that is not the source rate. The hot part of `gates` goes to h0. Each group can have its own speed grid: the cold gas no longer pays for the 900 eV tail.
- **Preconditioner:** still acts on c, with its own rate. c now exchanges a few percent with the groups, which the preconditioner does not see. Expected to survive, a few more GMRES steps [E]; not tested.
- **Cost:** 5-7 sweeps instead of 1 per evaluation: seconds to about a minute at 15 mm [E].
- **Weak:** shape after a collision is a Maxwellian (really spread evenly between zero and the full energy); hot-hot collisions left out; 6 % density error if the hot gas carries most of the pressure.

**Candidate 2: two species with pairwise targets** (published). One extra sweep, same changes in dvm.py. Take it if the user wants only a published model as it is.
Knowing its error: the cold molecules that were hit heat the whole cold gas in the next collision.

**One test each, not JT-60SA** (reference: DSMC with the cross section table, itself first checked against SPARTA or the reviewer's answer):
- *Uniform gas:* 1, 5 and 20 % at 13 eV in 300 K gas. Pass: energy distribution of the slow molecules, and mean speed (= flux to a wall), within 2 % of DSMC at 1, 3 and 10 collisions per hot molecule. (Not run yet.)
- *Slab as in section 2:* tau 0.3 to 30, hot share 2-20 %, 3000 to 75 000 K. Pass: density within 2 %, pumped fraction within 0.002, energy to the wall within 1 %. Now met by candidate 1 for tau up to 3, not at tau 5 with 20 % hot.
- *Must not get worse:* no hot gas gives today's result to all digits; hot group at 300 K gives the one-gas result within 0.5 %; heat between plates and the published channel benchmarks.

## 6. Uncertain
Cross section 1-100 eV (25 % to a factor 2); energies given are for a target at rest; anisotropic scattering (only Qm is used); slab only, spectrum replaced by one Maxwellian; DSMC unreviewed;
candidate 1 as a whole is not published as far as found (a search of about an hour, not exhaustive).

## 7. Papers to get through the university
1. Bobylev, Bisi, Groppi, Spiga, Potapenko, Kinet. Relat. Models 11 (2018) 1377 (pairwise BGK).  2. Bisi, Groppi, Lucchin, Martalo, Kinet. Relat. Models 17 (2024) 674 (mixed Boltzmann-BGK).
3. Varoutis et al., Fusion Eng. Des. 121 (2017) 13 (DIVGAS against EIRENE).  4. Stamnes, Lie-Svendsen, Rees, Planet. Space Sci. (1991), doi 10.1016/0032-0633(91)90022-3 (suprathermal particles).
5. Gabetta, Pareschi, Toscani, SIAM J. Numer. Anal. 34 (1997) 2168 (expansion closed with a Maxwellian).  6. Phelps erratum, J. Phys. Chem. Ref. Data 20 (1991) 1339: **check whether it touches Table 10**.
7. Silvera & Goldman, J. Chem. Phys. 69 (1978) 4209, and measurements of H2-H2 scattering at 1-100 eV if they exist.  8. Andries, Aoki, Perthame, J. Stat. Phys. 106 (2002) 993.
