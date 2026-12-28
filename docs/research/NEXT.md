# Work list for autonomous work (user, 2026-12-24 22:05). Read this first after a restart
**Aim: better accuracy, without overfitting to the existing cases. Start simple with only D2 molecules, add complexity step by step.** The physics must hold for all machines.
Keep working until the usage limit; go on by itself after it resets. When the list is empty: choose the next improvement yourself, nearest to the aim. Update this file after every step.

## NOW (user, 2026-12-26 about 17:15): agents on what is open, and references that do not depend on EIRENE
EIRENE uses BGK itself, so agreement with EIRENE does not show that the answer is right. Next to the EIRENE cases: published reference solutions in the transitional regime (box, channel, slit with inlet and
outlet); take their numbers, not their method, and compare all our models. Four agents, 2 cores each (run10: 3, note: 1), started 17:25 on the interactive session of mindwell (until 2026-12-27 about 09:15):
| Track | Worktree / branch | Report |
|---|---|---|
| Published references | benchmarks, av/benchmarks | 2026-12-26-published-references.md |
| Pump balance of run10 (2 % against 5 %), then the loop with its walls and pump | collision-research | 2026-12-26-run10-pump-and-loop.md |
| Size of each approximation, time step at Kn 0.3 | collision-research | 2026-12-25-why-not-exact.md |
| D atoms, D with D2 | atoms, av/atoms | 2026-12-26-atoms-design.md, -atoms-results.md |
Every finished track goes to a reviewer agent, then a report to the user.
**User, 2026-12-26 (evening): the benchmark cases with accurate solutions are the main thing; Claude decides itself which local runs to do** (Slurm jobs are still asked). Order when cores or usage are short:
1. Published references (done, 6a872e4 on av/benchmarks, with the reviewer) and constructed solutions (av/manufactured). Then: corrections, one command that runs all benchmarks for all models, more references from other groups.
2. Note on the size of the approximations. 3. run10 loop. 4. D atoms (reviewed; corrections, then plate 74). 5. EIRENE copy of run10 with corrected masses on the D-D2 cards, scratch only.
Not now: temperature groups for D-D2.
State 23:20:
- **Published references, both rounds: done and reviewed** (av/benchmarks, f914533; findings_published.md, findings_published2.md). One command: docs/research/reference_checks/benchmarks.py (39 cases, 45 min on one core).
  Heat between hot and cold walls: BGK 3-25 % too low, with EIRENE's rate up to 41 %, Shakhov and ES-BGK within 5 %. Flow at one temperature: BGK and Shakhov +1 to +4 %, ES-BGK +1 to +7 %. EIRENE's rate 1.38 x real D2 at 300 K, 1.01 at 812 K, 0.84 at 1500 K.
  Advice of the reviewer: groups with hot inflow, Shakhov for cold gas, BGK with EIRENE's rate only to compare with EIRENE. No published 2D case with hot gas streaming into cold gas, none with D2.
- **Running: groups with Shakhov instead of ES-BGK in the cold group** (existing option, test only): 2026-12-27-groups-with-shakhov.md on av/benchmarks. Default model to be chosen with the user.
- **Constructed solutions: reviewed** (24be645 on av/manufactured; findings_manufactured.md): the code solves its equations (second order). Groups that do not settle: stop criterion of the test, not real cases. Best new test: box with cold gas and a hot beam, no source,
  against particles (rms density error at Kn 1 / 0.3 / 0.1: BGK 5.7 / 10 / 10, Shakhov 4.1 / 6.6 / 5.5, ES-BGK 3.2 / 4.8 / 3.1, groups 0.6 / 1.9 / 2.3 %). Being added as benchmark, with a balance per group as check.
- **Size of each approximation: done, reviewed, corrected** (727bd44; findings_exactness.md): all steps together -0.65 % (Kn 1) and -1.2 % (Kn 0.3) of the pumped fraction with hot gas, +1.3 % with cold gas. The gap of 0.3-0.4 % was in the test simulation, not in the solver.
  Open, low priority: step_dsmc modes 111 and 112 shift the answer, do not use them; two repairs failed (claude_keep/exactness/unfinished). Steps 3 and 4 are only known together.
- **D atoms and run10 with plate 74: reviewed twice**, note being corrected. Pumped in run10 uncertain by about 5 % because we let the gas enter straight down (cosine), while EIRENE's gas skims across the gates.
- **run10 loop and swapped card masses: reviewed** (findings_run10.md). Swapping the masses of the two D-D2 cards is the right scaling (rate at T/2 for both), D2 pumped +4.1 +- 1.0 %. Loop -1.9 / -4.3 / +5.1 %: the same without collisions, so the
  hand-over at the gates, not the collision model; with counted first hits about +1.5 / -1.3 / +1.0 %. +2 % in pumping open. Collisions raise pumping by +14 (EIRENE) and +15 % (ours), each on its own input.
- **Started 2026-12-27: direction and place of the gas at the gates as input**, worktree gate-inflow, branch av/gate-inflow, core 22.
- **After the benchmarks: direction and place of D and D2 at the gates as input.** Same cause as gate 1 coming out low (2026-12-25-why-gate1-is-low.md). Momentum per triangle is in fort.46.
State 2026-12-27 08:20 (interactive session ends about 09:10):
- **Gate inflow measured in EIRENE: done, reviewed, corrected** (2026-12-27-gate-inflow.md; findings_gate_inflow.md). Closed loop, run10 plasma: +1.4 / +0.6 / -0.8 % (pumped / gate 1 / gate 2; was -1.9 / -4.3 / +5.1), errors about 1 / 0.4 / 0.4 %. The pumped excess is not shown to be real. Test plasma -0.1 / +0.2 / -0.1 % (error 0.5 %). Not for collisions="real" yet.
- **Groups with Shakhov in the cold group** (f35ce53 on av/benchmarks): reviewed (findings_shakhov.md), note corrected. Outcome: an option, ES-BGK stays the default, one model for a whole series.
- **Box with a hot beam** as benchmark (65011df on av/manufactured), final 8ff2ee2; balance check per group (6d1259c) reviewed, right (findings_box.md). Limits: a nearly empty group gives nan and never warns; in normal cases only a warning, the result is still returned.
- **Merged 2026-12-27 08:24 into this branch:** av/benchmarks (4caafb4), av/gate-inflow (d6a6882), av/atoms (108cb1a), av/manufactured (8ff2ee2); state before: tag before-merge-1227. Corrections from here on go on this branch, not on the four.
  Found in the merge: the temperature groups left out the measured inflow (arriving) without a word; now refused (137673c). Groups with plates: balance per group closes to 5e-5.
  tests/test_box_regression.py failed since it was made in this environment: rounding (1e-12) and another numbering of the nodes by gmsh; now compared to rounding, node by node.
- **Checks on the merged code (27 Dec 08:46):** all normal tests and the 11 slow ones pass; benchmarks.py, 45 cases, 350 runs: no cell moved by more than 0.1, no run newly fails (claude_keep/merge_check/).
- **Default model for real D2: decided by the user (27 Dec): ES-BGK with temperature groups.** collisions="real" is now the default of model.solve and atoms.solve (with D atoms the D2 is still one gas, without groups). The scripts that compare with EIRENE name "eirene".
- **Continuum end closed (27 Dec, user asked for it):** lid-driven cavity against Navier-Stokes, 2026-12-27-continuum-cavity.md, in benchmarks.py and the tests. Not reviewed.
- **Draft report on the H-H2 card masses:** 2026-12-27-draft-report-H-H2-card-masses.md, sent to the user, who sends it.
- **Version 1 fixed (27 Dec 11:35, user's wish: a state to go back to):** tag model-v1 (19ff6de), docs/model-v1.md, stored answers in tests/test_version1.py; branch and tag pushed to GitHub. New work on branches from this tag; run test_version1.py after every change of the solver.
- **Version 1 reviewed (findings_v1.md), corrected as model-v1.1 (4fc0250), same solver.**
- **Version 2 (27 Dec):** tag model-v2, docs/model-v2.md: measured inflow for the standard model, reviewed (findings_real_inflow.md). Inflow of run10 against particle simulation: pumped -1.2 %, gates 0.1 %. Known limit: fast narrow beams in dense gas (groups sort products by temperature only).
- **Running (user said yes 27 Dec):** size of the rotation of D2 (worktree rotation, av/rotation). Then to the reviewer.
- **Closed loop with the standard model on run10 (frozen plasma): done** (2026-12-27-real-inflow.md, g): stable; pumped 6-7 % less than with EIRENE's collisions; the particle simulation is on the side of the standard model (EIRENE's 4.5 to 7 % high, ours 0.5 to 2.8 % low, depending on the cross section). Reviewed (findings_run10_dsmc.md): the cause is the form of BGK with one temperature, not EIRENE's rate.
- **Speed:** run10 166 to 99 s, merged. Left: choosing the groups 43 s (skipped with start=), exchange in Python about 25 s.
- **Rotation of D2: done, with the reviewer** (av/rotation, 2026-12-27-rotation.md): at most about 0.1 % on pumping at Kn 0.3 and thinner, not to be built in; heat to the walls misses up to half. Rotation of the incoming molecules unknown.
- **Next:** prepare the SOLPS run with a plasma that responds and ask.
- **Version 3 (28 Dec):** tag model-v3, docs/model-v3.md: solver of v2.1 with a plasma that responds (step 2 of the plan). Reviewed (claude_keep/reviewer/model_v3/review.md), text corrected as model-v3.1, same solver. Open: compare the targets, a longer loop, repeat with TRIM.
- **Running (28 Dec, user said yes):** step 3, D atoms with temperature groups and measured inflow, worktree atoms-groups, branch av/atoms-groups; default stays as it is until the user decides. Finished 28 Dec (01b8232), with the reviewer.
- **Reflection (28 Dec):** the production runs use a constant fast reflection of 0.1 instead of TRIM; to be corrected together with the balance settings before run1-run10 are redone.
- **Work plan, agreed with the user (27 Dec):** 1. D2 only, fixed plasma: version 1, plus the measured inflow for the standard model. 2. The same with a plasma that responds (SOLPS run: prepare it, then ask with script, partition, nodes, cores, walltime). 3. D atoms at the same quality, then helium or neon if the user needs them. Another machine: open.
- **Later:** gate inflow for D. Only if longer EIRENE runs show it: pumped excess in the run10 loop.

## FIRST (user, 2026-12-25 about 12:00; goes before the ladder below)
Stick to the basics: one working model with the core physics, the same settings for every case, nothing tuned. It does not have to be 100 % accurate.
1. Freeze that model. Run it on all shielded cases of the user (cold, with and without collisions) and the hot ones.
2. Report together: speed-up against EIRENE, where the time goes (bottleneck), error per case, and whether a general solution for the error exists.
   Never optimise the error at one spot (a gate) if that can make another case worse.
3. Report back with a notification on the phone. Then the user and Claude choose the improvements together; no further accuracy work before that.

## Rules (short)
- No jobs without the user's yes (sbatch, srun, salloc, scancel): collect them under "Ask the user". Tests and small EIRENE copies run on the interactive session (8 cores; copies in $VSC_SCRATCH).
- Existing literature first, no invented methods, no fitted numbers. A mismatch means: look for the missing physics or the numerical error, never adjust a number.
- Write only in this worktree, scratch, memory and /tmp/claude-2538070. solps-iter read-only, the Eirene module never. Commit locally after every step, no push (was refused), no Claude lines in commits.
- Every finished piece goes to the reviewer agent (or a new one after a restart). Withdraw wrong statements openly.
- Accuracy is judged on: published benchmarks, particle simulation (DSMC) and EIRENE, over Kn, temperature and geometry. A new step must not make an earlier benchmark worse.

### State of FIRST (2026-12-25 11:55)
- **Done and reported to the user (2026-12-25, notification sent):** 2026-12-25-model-comparison.md (all_cases.py, all_models_dsmc.py). Main numbers checked against the raw files; the reviewer has it now.
  **User, 2026-12-25 (answer to the question): "yes, build and test the temperature groups for hot D2".** So energy groups are approved: build, test on all EIRENE cases, DSMC cases and other geometry, compare
  with the ladder (same table), reviewer, then report. Alongside: helper equations off in thin gas (small speed gain).
- **Groups built, reviewed, corrected (14:00):** collisions/groups.py, section "Model 8" of the comparison note: 11 real-D2 cases pumped 1.1 / 2.1 %, density 0.9 / 2.0 %; smallest of all models. Findings: claude_keep/reviewer/findings_groups.md.
  **User, 2026-12-25 (about 13:50): "yes, keep ES-BGK and build the collision switch".** Done: collisions/model.py (eirene, real, none; default eirene), COLLISIONS= in the coupling scripts, note on the coupling. With the reviewer.
  **User, 2026-12-25 (about 14:05): "run the full coupling loop with real D2"** and an agent on the best number of velocity / temperature groups (literature + measurements), then a plan to decide on together.
  **Loop done and reported (14:50):** pumped 0.2943 against 0.3161 with the collisions of EIRENE (-6.9 %), settled; last section of the note on the coupling. Fix for dense hot gas is in the solver.
  **Number of groups: done, main claim repeated, not reviewed** (2026-12-25-velocity-and-temperature-groups.md). Plan put to the user (15:20): nothing is built before the answer.
  **User said yes; built** (section 4 of the same note): number of speeds and of temperature groups chosen by the run, faster settling. Reviewed, corrected (same note, "After the review"), second look by the reviewer. Refined (uneven) groups: tested, user said yes, built in (last section of the note), with the reviewer. Overview for the user (groups, speed, accuracy): docs/research/2026-12-25-groups-overview.*, sent.
  **User, 2026-12-25 (about 17:30): "yes, repeat the EIRENE comparison at the real density".** Running since 17:50 as local processes: claude_keep/density_loop.sh, RATE=0.0705 (5e18 /m3, the plasma of the tests
  on the full torus) and RATE=0.55 (3.9e19, density of run10); results in scratch coupling_test/dens_real and dens_run10. Then: section in the note on the coupling, reviewer, report + notification.
  First part in and reported (18:20): 5.2e18 /m3, EIRENE's collisions, 3 pairs: pumped 0.3003 +- 0.0002 against 0.3005 +- 0.0008 (EIRENE alone), up gate 1 -0.4 +- 0.2 %, gate 2 +0.2 +- 0.3 %. Real D2 and dens_run10 still to come.
  Real D2 at 5.3e18: pumped 0.2983 (-0.6 +- 0.1 % against EIRENE's collisions), reported 18:50. dens_run10, EIRENE's collisions: pumped +0.4 +- 0.2, gate 1 -0.6 +- 0.1, gate 2 +0.3 +- 0.2 %, reported 19:12; real D2 pumped 0.2941 (-4.6 +- 0.1 %), done 19:27. All in the last section of the note on the coupling; reviewed (findings_density.md), corrected: not the collisionality of the runs themselves (walls 300 K, pump 30 %).
  Next to choose with the user: the loop with the walls and pump of run10.
  **User, 2026-12-25 (about 19:15): "put an agent on why gate 1 comes out low".** Done, reported 20:00, with the reviewer (2026-12-25-why-gate1-is-low.md): the hand-over at the gates (place and direction of the D2 coming down), not the collisions. Fix possible, not built: ask the user.
  **User, 2026-12-25 (about 17:45): why is an exact match not possible, which assumption breaks it?** With an agent (note 2026-12-25-why-not-exact.md, work in claude_keep/exactness/). Report back.
  To choose with the user: speed of the hot cases, then atoms. Not checked: hot walls with groups, inflow near 424 K.
- Still finishing, started before this: fine-cell simulations a51-a54, reviewer (findings in claude_keep/reviewer/findings.md).
- Parked: run10 with only D2-D2 in EIRENE (scratch coupling_test/real10_only_d2d2, done) against our solver (real_case_model.py, geometry jt60sa_subdivertor_run10; not working yet).
  **SOLVED 2026-12-26 (2026-12-26-run10-pump-and-loop.md): D that leaves the pump as D2, and plate 74 missing from our list; the pump takes 5.000 %.** Was: at the pump surface of run10 hits minus re-emitted D2 is 2 % of the hits, not the 5 % of the input, and the gas below the gates is 4 % out of balance when 5 % is assumed.
  Sort this out before using any run10 number with "0.05 x hits"; the relative change of the hits (+31 %) does not use it.

## Ladder: one step at a time, each with its test before going on
1. **D2, one gas, 300 K:** in place Kn inf to 0.01. Published channel flow, thermal creep, heat flow and a second geometry are standard tests (tests/test_benchmarks.py, 10 s).
   Slit into vacuum at delta = 20: W = 1.476 / 1.511 / 1.529 with outer distance 5 / 10 / 20 a, 1.546 extrapolated, against 1.535 (DSMC, hard spheres): done (audit_slit.py, BGK). Shakhov next to a vacuum finds no solution; ES-BGK (es=True) does at delta 20, not at delta 1.
2. **Viscosity of real D2:** done, `rate=collisions.gas.rate_d2` (Assael 1987, table; its printed formula is off). EIRENE's rate stays the default, for comparing. Effect per Kn: in the audit note.
3. **Heat:** plates at a temperature ratio of 7 done (audit_plates.py, standard test): Shakhov within 0.5 % of the published Shakhov solution and 3 % of DSMC; BGK -26 % in dense gas. To do: rotation of D2 (published models: Holway, Rykov, Andries; paper of
   Frezzotti et al., Politecnico di Milano, re.public.polimi.it 11311/844592; the download needs a browser). Shakhov is not a general default: with the measured hot inflow treated as one gas it pumps 17 % too little.
4. **Hot D2 in cold gas** (20 % of the inflow, mean 13 eV): the weakest point. Note 2026-12-24-hot-molecules-collision-model.md. BGK pumps 5-6 % too much for the measured gas (DSMC with tabulated cross section 0.2943, no collisions 0.2971, BGK 0.310).
   a) DSMC with the table of the cross section as referee (reviewer's copy in /tmp/claude-2538070/review; get it into reference_checks, have cross.py checked).
   b) Done: collisions/hot.py, hot gas and cold gas with a target per pair (published: Bobylev et al. 2018): within 2.1 % of DSMC in three cases, where BGK is up to 10 % off. Table in the audit.
   c) Done: seven more cases (hot_dsmc.py, table in the audit). Smaller density error than BGK everywhere (not always a better pumped fraction), but with much hot gas or a room many free paths wide the density is 7-14 % off: not general.
   c2) Cold gas with ES-BGK (es=True): density error 0.9-8.9 %, smallest in all four cases, pumped +1.5 to +2.5 %. Best published choice so far. Measured JT-60SA inflow +0.7 %, 2900 K +0.9 %, 20 000 K +1.4 % with one cross section in both. To do: why always high.
   d) Dense gas (ITER, DEMO): energy groups (note on hot molecules, candidate 1). Each idea published, the combination not: **ask the user first**.
5. **Real cases:** run10 in EIRENE with and without collisions (real_case_*.py) against our solver with the measured inflow.
6. **D atoms** in the gas below the gates, after 1-5 (notes atoms-methods, micro-macro-afn). **The user agreed on 2026-12-25 10:30:** "First for the molecules only. And if you're happy with that, you can extend it to atoms as well."
   So implement without asking again, once D2 holds from free molecular to fluid: published benchmarks and checked DSMC, also for hot inflow (step 4), over Kn, temperature and geometry. Write down why the molecules are good enough before starting.

## State (2026-12-25 11:45; new interactive session until 2026-12-26 03:39)
1. Timer is set (it came back with the chat). To run without VS Code the user types: bash /scratch/leuven/380/vsc38070/claude_keep/start.sh. After a new job: /tmp is new, copy env.sh from claude_keep to /tmp/claude-2538070.
2. All models pump 0.4-2 % too much at 300 K, more at low Kn. Not the gas (same_gas.py, 0.1-0.4 %), not our solver (converged to 0.0001), at Kn 1 not the cells of the simulation (a41). At Kn 0.3 and 0.1 the cells may be too coarse: done for Kn 0.3 (6 mm): the plus drops from 1.5 to 1.0 % (BGK). Kn 0.1 with about 2 mm still to do; the rest (0.4-1 %) is the model itself or isotropic scattering in the simulation.
   Hot case (Kn 1, 12 % at 20 000 K) with 7.5 mm: 0.2440 instead of 0.2436, so nothing changes there either (two gases with ES-BGK +1.9 / 4.0 %).
3. Reviewed: hot.py, hot_dsmc.py, audit_plates.py (last section of the audit). Not reviewed: ES-BGK (es=True in dvm.py, `stress` in dgsweep.c), same_gas.py. The reviewer has these since 11:45.
4. Use one cross section table in models and simulation in every comparison (same_gas.py does; the tables of hot_dsmc.py do not).

## Running or to finish
- tests/test_box_regression.py: two tests fail (mesh not bit-identical to the stored one), also at 15099c5 and with radiosity/ unchanged. Probably the gmsh version (4.14.0 in env.sh); check in the environment the reference was made in. All others pass (2026-12-25 11:30).
- Done: coupling with collisions closed with EIRENE three times: pumped 0.3161 +- 0.0002 against 0.3161 +- 0.0008; gate 2 +1.0 +- 0.4 %, cause open.
- Done: run10 in EIRENE, collisions raise pumping by 31 +- 2 %, of which D2-D2 about 12 and D with D2 about 16 (EIRENE, BGK, frozen plasma). So step 6 matters for real cases.
- To the reviewer: collisions/hot.py, `partner` in dvm.py and `mix` in dgsweep.c, hot_dsmc.py, audit_plates.py.
- D2 at 300 K in denser gas against DSMC (Kn 0.1-3, step.toml): /scratch/leuven/380/vsc38070/claude_keep/hot/a21-a24.txt, ; a31-a36 with ES-BGK, started 11:17 (a31, a32: Kn 0.3 and 0.1, longer).

## Ask the user
- A finer EIRENE mesh for shielded_kn0p5_coll (5 mm below the gates): expected 0.421 instead of 0.4137. Needs case setup and a job (1 node, 96 cores, guess 2-3 h).
- Papers: lists at the end of the notes.
