p = "/vsc-hard-mounts/leuven-data/380/vsc38070/reduced_model_subdivertor/.worktrees/collision-research/docs/research/2026-12-24-hot-molecules-collision-model.md"
s = open(p).read()
def cut(a, b, new):
    global s
    i = s.index(a); j = s.index(b, i); s = s[:i]+new+s[j:]
s = s.replace("(`cross.py`, `visc.py`, `slab.py`, `slab.c`, `gen.py`, `gen2.py`). New and unreviewed.", "(section 2: `slab.py`, `slab.c`, `gen.py`, `lev.py`, `box2.py`; section 1: `cross.py`, `visc.py`). New and unreviewed; /tmp is not kept.")
cut("## Answer", "## 1. Physics", """## Answer
1. **The collision rate is not the main problem, the target is.** BGK sends a hot molecule *and the cold gas around it* to one Maxwellian at the mean temperature. In a real collision
   one hot molecule shares its energy with one cold one; the rest of the cold gas notices nothing. Shakhov and ES-BGK have one target too; a rate that depends on the speed does not repair it.
2. **"Hot molecules hardly collide" is true for JT-60SA over 45 mm, not for ITER and DEMO.** A 13 eV D2 flies about 0.7 m at 4e19 m^-3, but 12 mm at 10 Pa and 3 mm at 45 Pa (300 K).
3. **No published model was found that does exactly this** (hot group of the *same* gas, steady, deterministic, tested against DSMC). The parts are published.
4. **Candidate 1: energy groups.** Cold gas with Shakhov, plus about 8 groups of hotter molecules, each a factor 2 apart in temperature. In a slab the density error is 0.1-1.8 % where BGK has 7-37 %.
   Published idea (multigroup slowing down, pairwise collision terms), but **this combination is ours: the user has to agree.** Still weak in dense gas: energy to the wall up to 8 % low, pumped fraction up to 0.010 high.
5. **Candidate 2, published as it stands:** hot and cold as two "species" with pairwise targets. Good in thin gas (4 %), hardly better than BGK in dense gas (24 %).

""")
cut("## 2. Test", "## 3. Models", """## 2. Tests of the models against DSMC [R]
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
- Factor 1.4 between the groups instead of 2 at tau 5: density 1.1 %, pumped 0.3041: about half of the error is resolution, the rest is the model. Factor 4 is too coarse (7-11 %).
- Mesh and velocity grid (all but the energy groups), DSMC cells and step were refined at tau 5: under 0.3 % change. Energy groups conserve particles and energy across the slab to 4 digits.

**Uniform gas**, 1 % at 75 000 K in 300 K gas, mean speed (= flux to a wall) against DSMC after 0.6 / 2 / 6 collisions per hot molecule: BGK +14 / +28 / +21 %, two species +3 / +15 / +19 %,
groups by collisions +1.0 / +3.6 / +5.9 %, **energy groups +0.1 / -0.3 / -2.1 %**. With 5 and 20 % hot (after 2 and 4 collisions): energy groups within 2.4 %.

""")
s = s.replace("| **candidate 2** and building block of 1. In these papers no DSMC test seen |".replace("| **candidate 2**", "**candidate 2**"), "**candidate 2**; the pairwise structure is used in 1. In these papers no DSMC test seen |")
s = s.replace("right physics for the hot part; background fixed; slab only. Good referee |", "**basis of candidate 1**: right physics for the hot part; there the background is fixed, slab only |")
s = s.replace("**basis of candidate 1.** They use it for one time step, not for steady groups in space |", "basis of \"groups by number of collisions\" in section 2; less accurate than energy groups |")
s = s.replace("No help alone. The idea of the split is what candidate 1 uses |", "No help alone |")
cut("**Candidate 1: groups", "## 6. Uncertain", """**Candidate 1: energy groups with real pair collisions.** Group 0 = cold gas with its own Shakhov term; groups k = 1..8 at 300 K x 2^k up to the hottest inflow.
- Each group: `v.grad f_k = S_k - f_k sum_j K_kj n_j`. Every pair of groups i, j collides `K_ij n_i n_j` times, with `K = g Qm(g)` at the mean relative speed (eq. 16 of 2505.19735), from the cross section table.
- Products: spread evenly in temperature between T_i and T_j + m |u_i - u_j|^2 / (3 k), at the mean velocity of the two; then divided over the two nearest groups so that number, momentum and energy are exact. S_k = one Maxwellian.
  For Maxwell molecules without drift the even spread is the *exact* Boltzmann result for two Maxwellians [E, from the Fourier form of Bobylev; checked in the uniform gas test]. Scattering is taken isotropic.
- No fitted number: the factor between the groups is a resolution. Whatever hits a wall comes back in group 0. No hot gas: exactly today's model.
- **dvm.py:** products are never hotter than the hotter partner, so the groups are solved from hot to cold in one pass, then group 0. A group sweep is today's BGK sweep: `sig` = its loss rate, source moments = products / loss rate.
  Only group 0 needs a source of two Maxwellians (small change in `dgsweep.c`). New unknowns: density, flow and temperature of each group (4 per corner, 8 groups), or a fixed-point loop around the present Newton.
  Inflow goes to the nearest groups, so a measured spectrum fits in. Each group can have its own short speed grid: the cold gas no longer pays for the 900 eV tail.
- **Preconditioner:** stays for group 0, which holds 74-99 % of the molecules. Molecules that move between the groups are not in it. In the slab plain iteration needed at most 1.4 times as many rounds as Shakhov; GMRES in 2D is untested.
- **Cost:** about 9 sweeps instead of 1 per round. Guess: 10 s to 2 min at 15 mm [E].
- **Weak:** heat flux in dense gas (energy to the wall 2-8 % low): the products forget that the faster one flies more forward. Kosuge 2009 (paper 6) matches these moments for mixtures. A quick try of that
  kind on the groups by collisions did not help, so get the paper first, do not tinker.

**Candidate 2: two species with pairwise targets** (published). `u* = (u_c + u_h)/2`, `T* = (T_c + T_h)/2 + m |u_c - u_h|^2 / (12 k)` (eqs. 14-15 for equal masses). One extra sweep, unknowns of a second gas, same preconditioner.
Only for thin gas (tau up to about 1). Its error is understood: a cold molecule that was hit heats the whole cold gas in its next collision. Our advice: not worth building, step 0 does better there.

**One test each, not JT-60SA** (reference: DSMC with the cross section table, itself first checked with a public code such as SPARTA):
- *Candidate 1:* the slab and uniform gas above, tau 0.3 to 50, 2-20 % hot, 3000 to 75 000 K. Pass: density within 2 %, pumped fraction within 0.003, energy to the wall within 3 %, mean speed within 2 %.
  Now: density passes everywhere; pumped fraction and energy only up to tau 3 with little hot gas. **So it does not pass yet for ITER-like density.** Then the same in 2D: hot jet into a square box.
- *Candidate 2 and step 0:* same slab, tau 0.1 to 1, density within 2 %. Now: step 0 passes, candidate 2 does not (3.8 %).
- *Must not get worse:* no hot gas gives today's numbers; heat between plates (300 / 1000 K) and the published channel benchmarks.

""")
cut("## 6. Uncertain", "## 7. Papers", """## 6. Uncertain
Cross section 1-100 eV (25 % to a factor 2); real scattering is more forward than assumed (only Qm is used); slab only, hot spectrum = one Maxwellian; all DSMC here unreviewed; tau above 20 not run;
literature search of about an hour: "not published" means "not found".

""")
s = s.replace("6. Phelps erratum", "6. Kosuge, Eur. J. Mech. B/Fluids 28 (2009) 170 (mixture model with stress and heat flux, compared with Boltzmann).  7. Phelps erratum").replace("\n7. Silvera", "\n8. Silvera").replace("8. Andries, Aoki", "9. Andries, Aoki").replace("if they exist.  9.", "if they exist.  9.")
open(p, "w").write(s); print(len(s.splitlines()))
