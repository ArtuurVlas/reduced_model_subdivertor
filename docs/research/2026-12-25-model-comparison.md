# The models compared, from the simplest to the most advanced (2026-12-25)

Two questions: how fast and how accurate is each model on the 15 EIRENE cases, and does that ranking hold in other problems?
One fixed setting for every case and every model: 15 mm mesh, 48 directions, 12 speeds, each case solved from scratch on **one core**. Nothing was chosen per case.

## Corrections after review (12:20; the tables below are not changed yet)
1. **The particle simulation itself pumps too little, because of its cells.** The same particle code with BGK collisions, against the exact answer of dvm: 0.4 % low (Kn 1, 15 mm), 1.1 / 0.7 % (Kn 0.3, 12 / 6 mm), 1.6 % (Kn 0.1, 7 mm).
   With that and the 5 % lower rate of the simulated gas taken off, at 300 K: BGK with real viscosity within 0.1 %, Shakhov +0.6 / +0.2 / 0.0 % and ES-BGK +1.1 / +0.7 / +0.2 % at Kn 1 / 0.3 / 0.1.
   **Corrected again (reviewer, 13:50):** part of that cell error came from too few molecules per cell; at Kn 0.3 it is BGK +0.2, Shakhov +0.5, ES-BGK +1.0 % (estimate).
   So "+1 to +2 % left at 300 K, in all models" is mostly the reference. How large the cell error is with hot gas is not known yet.
2. **The +1.8 % at Kn 0.5 is EIRENE's mesh, now shown without our solver:** particles with BGK on 15 mm cells (EIRENE's size) give 0.4135 / 0.3139 / 0.2726, EIRENE 0.4137 / 0.3139 / 0.2724; 7.5 mm cells 0.4170; dvm 0.4211.
   A finer EIRENE run is not needed for this question.
3. ES-BGK is the worst of the three for pressure-driven flow at intermediate Kn (long channel, delta 1, against the Boltzmann equation of Wu et al., arXiv 1612.04488: BGK +2, Shakhov +3, ES-BGK +7 %); it is best for heat.
   So at 300 K model 4 is the best one, not 6 = 7.
4. The times are medians. The real-D2 cases used 28 speeds, the EIRENE cases 12.

## Model 8: temperature groups (corrected after review, 14:00)
`collisions/groups.py`. Gas in groups a factor 2 apart in temperature; every pair of groups collides, and the products go where the Boltzmann equation (Maxwell molecules, isotropic scattering) sends them.
No fitted number, and the 2000 K limit of model 7 is gone. The factor 2 is a resolution. Without hot gas it is exactly model 6. Same settings as the other real-D2 runs; mean / largest error in %.

**Corrected:** the first version had too few collisions between groups, 1.5 times too few at 300 K (Phelps' table stops at 0.1 eV and was kept constant below; the rate was taken at one speed). Now: the cross section that also gives the
viscosity of D2 (H2-H2 potential; 5-8 % high up to 600 K, 11 % at 1000 K, 19 % at 1500 K; the table of the simulation, `collisions/gas.py`), averaged over the relative speeds with the kinetic-theory weight for momentum and energy exchange. Chosen for that reason, not by error.
So the hot groups and the simulation now share one cross section. The cold gas does not: it has the measured viscosity, a collision rate 5 % higher than the simulation at 300 K and 11 % at 1000 K.

| Model | All 11 real-D2 cases: pumped | gates | mean density | The 6 with hot gas: pumped | mean density | Time with hot gas |
|---|---|---|---|---|---|---|
| 4 BGK, D2 | 1.8 / 5.0 | 0.7 / 2.7 | 4.6 / 17 | 2.6 / 5.0 | 7.7 / 17 | 1-4 s |
| 6 ES-BGK | 3.1 / 6.5 | 1.1 / 2.7 | 2.1 / 8.8 | 4.4 / 6.5 | 3.1 / 8.8 | 1-5 s |
| 7 two gases | 1.8 / 3.5 | 0.6 / 1.7 | 2.2 / 8.2 | 2.1 / 3.5 | 3.2 / 8.2 | 4-40 s |
| **8 temperature groups** | **1.1 / 2.1** | **0.4 / 1.3** | **0.9 / 2.0** | **0.7 / 1.9** | **0.8 / 2.0** | 8-73 s |

Pumped, per hot case: Kn 1 2 % at 20 000 K +1.9; Kn 3 12 % +0.7; Kn 1 12 % +0.8; Kn 0.3 12 % -0.2 (density -2.0); Kn 1 30 % at 3000 K +0.4; step geometry +0.2.

**Cases that were not used while building it** (error of the pumped fraction in %; density rms in brackets)
| Case | Simulation | 8 groups | 7 two gases | 6 ES-BGK | BGK with EIRENE's rate |
|---|---|---|---|---|---|
| All inflow hot and drifting (user's hot inflow, Kn 2.5), 10 mm | 0.4677 (5 mm: 0.4687) | +0.5 (1.1) | - | +2.6 (2.4) | +5.8 (6.2) |
| The same without drift, 10 mm | 0.4307 | +0.3 (0.9) | - | +2.7 (2.5) | +5.9 (5.2) |
| Measured JT-60SA inflow, 13 groups | 0.2964 | -1.0 | 0.0 | - | - |
| 2900 K below the gates | 0.3044 | -0.9 | +0.9 | - | - |
| 20 000 K below the gates | 0.3024 | -0.9 | +2.4 | - | - |

The last three simulations were repeated by the reviewer: the old 0.3052 (20 000 K) had another cross section and the old 0.2943 (measured) an older inflow. Statements based on those two are withdrawn, also in the audit.

- **Against EIRENE:** 7 of 8 cases as model 6 (0.5 / 2.0 %). Hot inflow: -3.9 % pumped, +4.4 % gate 1 (0.471 against 0.490). The simulation of real collisions gives 0.469, so EIRENE's collision model (one rate, everything relaxes to one Maxwellian) gives nearly all of it.
- **What is left is mostly the cold gas model, and its errors have opposite signs.** ES-BGK: +1 to +2 % for gas from the gates, -0.9 % for gas set free at the walls (reviewer, all at 300 K, constant rate; BGK -0.3, Shakhov -0.4).
  So part of the good average is cancellation. BGK or Shakhov is nearer in both kinds at 300 K, ES-BGK is needed for heat conduction in dense gas.
- Group width: all inflow hot 0.471 / 0.468 for ratio 2 / 1.41 (30 mm; the narrower one is nearer to the simulation), reviewer with the same rate 0.4673 at 1.26. Before the correction it converged to 0.453.
- The simulation is itself some tenths of a % low because of its cells: differences below about 1 % say little.
- **Time:** the user's hot inflow case 40 s (was 79: the inner loop ran 600 passes for nothing). Sweeps are 75 % of that.
- **Dense gas with only hot inflow (after the second review):** 5 times the density of the user's hot inflow found no solution. Two causes, both numerical: the extrapolation between rounds started too early (now only near the end), and the profile
  went below zero behind a beam that dies out within one cell (up to 0.6 % of the molecules appeared or vanished; now rebalanced). Now solved up to 10 times that density (Kn 0.25), balance within 1e-4. None of the numbers above changed.
- Not checked: walls of very different temperature together with groups, inflow just below the first group limit (424 K), other geometries than JT-60SA and step.

## Main table
Errors are |model - reference| in %, mean / largest over the cases. "Real D2" is our own particle simulation with cross sections from the literature.

| Model | Time per case | Faster than the EIRENE runs, in core time | **Against EIRENE** (8 with collisions): pumped | gates | density (rms) | **Against real D2** (11 cases): pumped | gates | mean density |
|---|---|---|---|---|---|---|---|---|
| 1. View factors, no collisions | 0.7 s | 140 000 x | 7.2 / 23 | 5.5 / 30 | 6.2 / 20 | 8.3 / 22 | 3.0 / 9.6 | 4.6 / 13 |
| 2. Fluid with slip | 1.6-5 s | only 2 of 8 cases solved | 8.1 / 12 (2 cases) | 5.5 / 8.9 | 4.3 / 6.4 | 2.8 / 8.1 (3 cases) | 1.4 / 3.8 | 1.8 / 3.8 |
| 3. **BGK, EIRENE's rate (basic model)** | 1.0 s | 100 000 x | **0.6 / 1.8** | **0.4 / 1.7** | **0.6 / 1.3** | 3.5 / 7.5 | 1.3 / 3.4 | 5.6 / 19 |
| 4. BGK, viscosity of real D2 | 1.1 s | 90 000 x | 0.6 / 1.3 | 0.4 / 1.2 | 0.8 / 2.2 | **1.8** / 5.0 | 0.7 / 2.7 | 4.6 / 17 |
| 5. Shakhov, real D2 | 1.3 s | 80 000 x | 0.9 / 3.8 | 0.7 / 3.9 | 1.2 / 4.7 | 9.0 / 24 | 3.0 / 11 | 11 / 31 |
| 6. ES-BGK, real D2 | 1.4 s | 80 000 x | 0.6 / 2.0 | 0.4 / 2.4 | 1.4 / 5.7 | 3.1 / 6.5 | 1.1 / 2.7 | 2.1 / 8.8 |
| 7. **Two gases, ES-BGK** | as 6; 4-40 s with hot gas | as 6; 2 000-25 000 x (estimate) | same as 6 here | | | **1.8 / 3.5** | **0.6 / 1.7** | **2.2 / 8.2** |

Without collisions (7 cases) models 1 and 3 are within 0.11 % and 0.02 % of EIRENE for the pumped fraction (EIRENE's own scatter between the runs: 0.014 %).

**Read this first**
- **EIRENE itself uses BGK with its own rate.** So model 3 has to win against EIRENE: it solves the same equations. That says the solver is right, not that the physics is right.
- Against real D2 collisions EIRENE is off too: pumped +2.4 % (300 K, Kn 1) and +4.8 % (hot inflow, Kn 2.5).
- So the ranking changes. Outside EIRENE, models 4 and 7 are best. Model 5 looks fine against EIRENE and fails with hot gas.
- "Real D2" is our own code: reviewed, isotropic scattering, uncertain by about 1 % near 3000 K; its cross section between 1 eV and 1 keV is an interpolation in the source. The 11 cases are in two geometries, 9 of them JT-60SA.

## Speed-up: what the number means
- **As the EIRENE runs were done [measured]:** 16-73 minutes on 96 cores (91 000-420 000 core-s) against about 1 s on one core: 45 000 to 490 000 times less core time, or about 500 to 5000 times less waiting.
- **At the same error [estimate]:** those EIRENE runs were far more precise than needed (scatter 0.05-0.08 % per iteration). With the same particles, stopped once the collisions have settled (10-40 iterations):
  10 000-100 000 x. If EIRENE were also run with just enough particles for our error, and settling and start-up were free: 5-1700 x. That lower end cannot really be reached. The truth lies in between and was not measured.
- EIRENE handles much more than this: atoms, ions, plasma, the whole vessel. In the runs with collisions its particles started at the gates only, but it still carries the full mesh.
- Our time leaves out about 0.6 s for starting the program and compiling, once per run.

## Per case: error of the pumped fraction against EIRENE, in %
| Case | EIRENE | 1 none | 2 fluid | 3 BGK, EIRENE | 3, fine mesh | 4 BGK, D2 | 5 Shakhov | 6 = 7 ES-BGK |
|---|---|---|---|---|---|---|---|---|
| Kn 30 | 0.3616 | -0.25 | no solution | +0.04 | +0.03 | -0.07 | +0.03 | +0.09 |
| Kn 10 | 0.3643 | -1.0 | no solution | +0.12 | +0.10 | -0.23 | 0.00 | +0.14 |
| Kn 5 | 0.3687 | -2.2 | no solution | +0.21 | +0.18 | -0.49 | -0.15 | +0.07 |
| Kn 2.5 | 0.3769 | -4.3 | no solution | +0.39 | +0.36 | -0.87 | -0.45 | -0.14 |
| Kn 1 | 0.3957 | -8.8 | -12 | +0.86 | +0.83 | -1.3 | -0.93 | -0.52 |
| Kn 0.5 | 0.4137 | -13 | -4.1 | **+1.8** | **+1.8** | -0.80 | -0.58 | -0.19 |
| hot walls, Kn 2.5 | 0.3439 | +4.9 | one temperature only | +0.07 | +0.03 | +0.26 | +1.4 | +2.0 |
| hot inflow, Kn 2.5 | 0.4903 | -23 | one temperature only | +0.91 | +0.92 | -0.81 | -3.8 | -1.4 |

- Basic model, gates: at most -0.9 % (gate 1) and -1.7 % (gate 2), both at Kn 0.5. Density rms at most 1.3 %, temperature 0.5 %.
- Fine mesh = 7.5 mm, 96 directions, 16 speeds, 8-31 s. It changes the pumped fraction by 0.04 % at most: **the numerical error is negligible, 15 mm is enough here.**
- The +1.8 % at Kn 0.5 is probably EIRENE's own mesh (cells larger than the free path): with EIRENE's cells copied into our solver it becomes -0.1 % (audit, section 2). That is an explanation made with our own solver, **not proof**. One EIRENE run on a finer mesh would settle it.
- Models 4-6 are closer to EIRENE at Kn 0.5 only because two differences cancel: EIRENE's mesh lowers the pumping, and so does the real viscosity.
- `shielded_kn0p1_coll` was never run. Below Kn 0.5 there is no EIRENE result.

## Does it hold elsewhere?
### Against real D2 collisions: error of the pumped fraction in % (models run now, simulations recorded earlier)
| Case | 1 none | 2 fluid | 3 BGK, EIRENE | 4 BGK, D2 | 5 Shakhov | 6 ES-BGK | 7 two gases |
|---|---|---|---|---|---|---|---|
| 300 K, Kn 3 | -1.6 | no solution | +1.3 | +0.4 | +0.8 | +1.1 | = 6 |
| 300 K, Kn 1 | -5.5 | no solution | +3.0 | +0.8 | +1.3 | +1.8 | = 6 |
| 300 K, Kn 0.3 | -14 | -8.1 | +4.3 | +1.0 | +1.3 | +1.7 | = 6 |
| 300 K, Kn 0.1 (simulation mesh too coarse, finer run going on) | -22 | +0.2 | +4.5 | +1.8 | +1.8 | +2.1 | = 6 |
| other geometry (step), 300 K, Kn 0.3 | -4.4 | -0.2 | +1.4 | +0.6 | +0.8 | +1.0 | = 6 |
| Kn 1, 2 % of the inflow at 20 000 K | -5.4 | - | +3.1 | +1.1 | -6.5 | +2.6 | +2.0 |
| Kn 3, 12 % at 20 000 K | -2.2 | - | +1.8 | +1.0 | -16 | +2.4 | +0.9 |
| Kn 1, 12 % at 20 000 K | -6.4 | - | +3.7 | +2.3 | -24 | +4.9 | +1.9 |
| Kn 0.3, 12 % at 20 000 K | -16 | - | +3.8 | +2.8 | -24 | +6.5 | +3.5 |
| Kn 1, 30 % at 3000 K | -11 | - | +7.5 | +5.0 | -2.6 | +5.1 | +2.5 |
| other geometry (step), Kn 1, 12 % at 20 000 K | -2.8 | - | +3.8 | +3.3 | -20 | +5.0 | +1.5 |

Recorded earlier, not in the averages above (particle simulation of the reviewer):
- The user's hot inflow case (Kn 2.5): 1 -20, 3 +5.8, 4 +4.0, 5 +0.8, 6 +3.4 %.
- D2 inflow as measured in EIRENE for JT-60SA: 1 +0.9, 3 +5.5, 4 +4.5 to +5.9, 5 -17, 7 +0.7 %.

BGK's good pumped fraction with hot gas hides a wrong gas: its mean density is 10-17 % too low with 12 % at 20 000 K at Kn 1 and below. Two gases: 3-8 % too low there.

### Against published results
In these tests the density is given in free paths, so models 3 and 4 are the same.
| Test | 1 none | 2 fluid | 3 = 4 BGK | 5 Shakhov | 6 ES-BGK |
|---|---|---|---|---|---|
| Long channel, delta 1 / 10 [reused; repeated by the standard tests today] | - | -23 / -3 % | -0.4 / 0.0 % | - | not tested |
| Thermal creep, delta 1 / 10 [reused] | - | - | +0.3 / -1.0 % | +0.4 / -0.8 % | no published value at hand |
| Heat between plates, temperature ratio 7, delta 10 / 1 / 0.1, against DSMC [reused; BGK at 0.1 run now] | +231 / +32 / +4 % (formula) | - | **-26** / -8 / -0.8 % | +0.1 / +3.0 / +1.2 % | -1.5 / +1.4 / +1.0 % |
| Slit into vacuum, delta 20 [reused], published about 1.535 | -35 % | - | +0.7 % (extrapolated) | **no solution** | -1.0 % (outer wall at 10 a; BGK there -1.6 %) |

Channel and creep compare with solutions of the same model equation, so they test the solver. Plates and slit test the physics, for noble gases.

## Is anything fitted?
No number was fitted to a result, neither of EIRENE nor of the simulation. So this is not overfitting; the errors grow elsewhere because **physics is missing**, mainly for hot gas.
| Model | Where its numbers come from | Chosen by hand |
|---|---|---|
| 1 | geometry only | - |
| 2 | slip and gate constants: published | corner rule 0.3, added after a failure at shallow corners |
| 3 | collision rate: copied from EIRENE | - |
| 4-6 | viscosity of D2: measured (Assael 1987); extrapolated above 2200 K. Prandtl number 2/3: theory for a noble gas, D2's rotation is left out | - |
| 7 | also the cross section of Phelps (1990), partly interpolated in the source | **"hot" starts at 2000 K** |

- That 2000 K limit matters. Hot inflow case: limit 900 K instead of 2000 K changes the error from +3.4 to +2.0 %. With 30 % at 3000 K: +2.5 % if it counts as hot, +5.1 % if not. It was not tuned, but it is a weak spot: the answer jumps when a gas crosses it.
- Mesh, directions and speeds were found sufficient on the JT-60SA geometry; check them again for a much larger room.

## Where the time goes
| Model | Largest part | Rest |
|---|---|---|
| 1 | which panels see each other: about 97 % (view factors 66 %, gates 33 %); solving the equations is nothing | |
| 2 | not split; 28-83 rounds, each builds and solves a sparse system | |
| 3-6 | **following the gas through the mesh: about 60-65 %** (860 000 combinations of triangle, direction and speed per flight, about 10 ms) | helper fluid equations 25-35 %, rest 5-10 % |
| 3, fine mesh | the same, 77 % | helper 21 % |
| 7 with hot gas | not split; solves hot and cold gas in turn, 3-10 times model 6 | |

- Mesh and sweep order: 0.03 s, once per geometry.
- **Easy win:** the helper equations cost time in thin gas. Kn 30: 2.2 s with, 0.47 s without; Kn 10: 1.1 against 0.55 s; Kn 2.5: about equal; Kn 0.5: 0.9 s with, 2.1 s without. Same answer. A switch based on free path against room size is general, not tuned to a case.
- Next: start from a solution of a similar case (always so in a coupled run) instead of from scratch.

## Errors that are left, and whether a general solution exists
| Error | General solution? |
|---|---|
| +1.8 % at Kn 0.5 against EIRENE | probably nothing to fix in our model; one EIRENE run on a finer mesh decides |
| EIRENE's rate gives too low a viscosity at 300 K (1-3 % too much pumping) | yes, done: measured viscosity (model 4). When comparing with or coupling to EIRENE keep EIRENE's rate |
| Heat conduction 26 % too low with BGK in dense gas | yes, done: ES-BGK (model 6), 1.5 % |
| Hot D2 in cold gas: density up to 8 % off (two gases), and the 2000 K limit | yes in principle: several hot groups, which also removes the limit. Parts published, the combination not |
| +1 to +2 % left at 300 K, in all models | unknown. Finer simulations are running to see how much is the simulation itself |
| Rotation of D2 | published models exist, not built |

## Which one as the general model?
- **To compare with or couple to EIRENE: model 3.** Same physics as EIRENE, 0.6 % mean and 1.8 % largest error, about 1 s.
- **For real D2 in general: model 7.** Without hot gas it is model 6 and just as fast. Smallest largest error (3.5 %) and right heat conduction. It is also the only one with a hand-chosen limit.
- **The simple model 4 is nearly as good for the pumped fraction** (same mean error, 1.8 %, largest 5.0 %), and best at 300 K (0.9 %). It loses on density with hot gas and on heat.
- The view that a basic model would do best in general is partly right: BGK with one better input beats the more advanced one-gas models 5 and 6 on pumping. Shakhov should not be used for hot inflow.

Scripts: `reference_checks/all_cases.py` (EIRENE), `all_models_dsmc.py` (real D2), `audit_extract.py`. Results: `/scratch/leuven/380/vsc38070/claude_keep/all_cases/`. EIRENE's fields are those of the last iteration. Not reviewed.
