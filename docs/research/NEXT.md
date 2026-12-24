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
   To do: slit or short channel at a large pressure ratio (published values needed; near-sonic flow is tested nowhere).
2. **Viscosity of real D2** (12.6 against 9.2 uPa s at 300 K; check the source): rate as a function of temperature, EIRENE's rate stays as option for comparing.
3. **Heat:** Shakhov as default for real D2 (nearer to DSMC); heat between plates at a large temperature ratio; later rotation of D2.
4. **Hot D2 in cold gas** (20 % of the inflow, mean 13 eV): model from the literature, note 2026-12-24-hot-molecules-collision-model.md (agent). Referee: DSMC, itself checked first (reviewer, measured cross sections).
5. **Real cases:** run10 in EIRENE with and without collisions (real_case_*.py) against our solver with the measured inflow.
6. **D atoms** in the gas below the gates, only after 1-5 (notes atoms-methods, micro-macro-afn). Research is done, no implementation before the user agrees.

## Running or to finish
- coupling_repeats.sh: three independent pairs with collisions (scratch coupling_test/rep). Until then "2 % below EIRENE" has no error bar.
- Done: run10 in EIRENE, collisions raise pumping by 31 +- 2 %, of which D2-D2 about 12 and D with D2 about 16 (EIRENE, BGK, frozen plasma). So step 6 matters for real cases.
- Reviewer: solver fix eabaa94, coupling scripts, audit and its DSMC, notes on atoms.

## Ask the user
- A finer EIRENE mesh for shielded_kn0p5_coll (5 mm below the gates): expected 0.421 instead of 0.4137. Needs case setup and a job (1 node, 96 cores, guess 2-3 h).
- Papers: lists at the end of the notes.
