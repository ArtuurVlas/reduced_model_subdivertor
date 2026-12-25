# Work list for autonomous work (user, 2026-12-24 22:05). Read this first after a restart
**Aim: better accuracy, without overfitting to the existing cases. Start simple with only D2 molecules, add complexity step by step.** The physics must hold for all machines.
Keep working until the usage limit; go on by itself after it resets. When the list is empty: choose the next improvement yourself, nearest to the aim. Update this file after every step.

## Rules (short)
- No jobs without the user's yes (sbatch, srun, salloc, scancel): collect them under "Ask the user". Tests and small EIRENE copies run on the interactive session (8 cores; copies in $VSC_SCRATCH).
- Existing literature first, no invented methods, no fitted numbers. A mismatch means: look for the missing physics or the numerical error, never adjust a number.
- Write only in this worktree, scratch, memory and /tmp/claude-2538070. solps-iter read-only, the Eirene module never. Commit locally after every step, no push (was refused), no Claude lines in commits.
- Every finished piece goes to the reviewer agent (or a new one after a restart). Withdraw wrong statements openly.
- Accuracy is judged on: published benchmarks, particle simulation (DSMC) and EIRENE, over Kn, temperature and geometry. A new step must not make an earlier benchmark worse.

## Ladder: one step at a time, each with its test before going on
1. **D2, one gas, 300 K:** in place Kn inf to 0.01. Published channel flow, thermal creep, heat flow and a second geometry are standard tests (tests/test_benchmarks.py, 10 s).
   Slit into vacuum at delta = 20: W = 1.476 / 1.511 / 1.529 with outer distance 5 / 10 / 20 a, 1.546 extrapolated, against 1.535 (DSMC, hard spheres): done (audit_slit.py, BGK). To do: Shakhov next to a vacuum finds no solution.
2. **Viscosity of real D2:** done, `rate=collisions.gas.rate_d2` (Assael 1987, table; its printed formula is off). EIRENE's rate stays the default, for comparing. Effect per Kn: in the audit note.
3. **Heat:** heat between plates at a large temperature ratio; later rotation of D2. Shakhov is better at 300 K and with hot walls, but **not** a general default: with the measured hot inflow it pumps 17 % too little (reviewer).
4. **Hot D2 in cold gas** (20 % of the inflow, mean 13 eV): the weakest point. Note 2026-12-24-hot-molecules-collision-model.md. BGK pumps 5-6 % too much for the measured gas (DSMC with tabulated cross section 0.2943, no collisions 0.2971, BGK 0.310).
   a) DSMC with the table of the cross section as referee (reviewer's copy in /tmp/claude-2538070/review; get it into reference_checks, have cross.py checked).
   b) Hot part without collisions + Shakhov for the rest (thin limit; valid when hot molecules fly much further than the room).
   c) Two species with a target per pair (published: Bobylev et al. 2018). d) Groups by number of collisions: best in the slab, but the combination is not published: ask the user.
5. **Real cases:** run10 in EIRENE with and without collisions (real_case_*.py) against our solver with the measured inflow.
6. **D atoms** in the gas below the gates, after 1-5 (notes atoms-methods, micro-macro-afn). **The user agreed on 2026-12-25 10:30:** "First for the molecules only. And if you're happy with that, you can extend it to atoms as well."
   So implement without asking again, once D2 holds from free molecular to fluid: published benchmarks and checked DSMC, also for hot inflow (step 4), over Kn, temperature and geometry. Write down why the molecules are good enough before starting.

## Running or to finish
- Coupling with collisions: the 1.3 % came from two approximations in our scripts, corrected; EIRENE runs again with the corrected flow (rep_energy, 2026-12-25 10:46).
- Done: run10 in EIRENE, collisions raise pumping by 31 +- 2 %, of which D2-D2 about 12 and D with D2 about 16 (EIRENE, BGK, frozen plasma). So step 6 matters for real cases.
- To the reviewer: slit benchmark, limiter in dvm.py, energy in maxwellians_from_spectrum, hot molecules note with slab.c and cross.py. Open from its report: S >= 20 needed above T_max 2400 K (default 12), wording in the atoms notes (43-68 %, only for histories spread like the flux), 'real collisions change almost nothing' in the audit.

## Ask the user
- Candidate 1 of the hot molecules note (groups by number of collisions, pairwise targets): every part is published, the combination is not.
- A finer EIRENE mesh for shielded_kn0p5_coll (5 mm below the gates): expected 0.421 instead of 0.4137. Needs case setup and a job (1 node, 96 cores, guess 2-3 h).
- Papers: lists at the end of the notes.
