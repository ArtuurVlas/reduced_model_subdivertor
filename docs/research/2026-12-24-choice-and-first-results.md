# Choice of method and first results (2026-12-24)

## Choice
Built: **long characteristics (tracks) with GMRES**, collisions/moc.py + tracks.c. BGK, unknowns n, u, T per triangle and the
re-emission per panel; the full Maxwellian and the density-dependent collision rate are handled in an outer loop.
Why, from the round 1 reports and the critic:
- UGKS: its advantage is cells larger than the mean free path; not needed down to about Kn 0.1 (ugks-finite-volume.md).
- Monte Carlo: no gain from Kn 0.1 up, and noise (monte-carlo-bgk-validity.md). Kept as an independent check.
- Two simple models: the gap between them is about Kn 10 to 0.1 (two-simple-models.md). Free-molecular stays the baseline.
- Integral equation with a dense or hierarchical matrix: exact without collisions, but everything is rebuilt when the density,
  and so the collision rate, changes. Second choice, and a possible check at high Kn.
- GSIS: speeds up a kinetic solver at the dense end. Later, only if the GMRES iterations become the bottleneck.
No publication was found that combines characteristics and GMRES for BGK gas (critic.md): the checks below carry the weight.

## Checks
| Check | Result |
|---|---|
| No collisions, against the view factor model | pumped 0.3604 (0.3605); gate split off by up to 0.0005 (48 line directions) |
| Gas in equilibrium | uniform to 1e-8 (Kn 10 and 1) |
| Particle balance | 1e-6 to 1e-4, set by the GMRES tolerance |
| Lid-driven cavity, linearised (reference_checks/cavity.py) | lid shear within about 1 %, vortex flow within 1 % of the published range, delta 1-10 |
| Independent Monte Carlo in the solver's own background, Kn 2.5 | change of the pumped fraction 0.0176 +- 0.0003, solver 0.0177 |

## Against EIRENE (change by collisions, x 1e-5; full Maxwellian, 7 mm mesh)
| Kn | pumped, solver / EIRENE | gate 1 | gate 2 |
|---|---|---|---|
| 30 | 128 / 119 | -46 / -45 | -82 / -74 |
| 10 | 425 / 391 | -199 / -180 | -226 / -211 |
| 5 | 891 / 827 | -465 / -425 | -427 / -403 |
| 2.5 | 1771 / 1644 | -977 / -910 | -795 / -734 |

Maps at Kn 10 and 2.5: density within 0.3-0.5 % rms, temperature 0.5 K, velocity about 2 m/s (rms velocity 112-116 m/s).
Time 6-11 s on 2 cores, against about 25 core-hours for EIRENE (which solves a more general problem and was not tuned for speed).

Kn 1 (4 mm mesh): pumped +3865 against +3522 in EIRENE (0.3986 / 0.3956), 10 % larger.

## Why the solver's effect is larger than EIRENE's
At Kn 10 and 2.5, change of the pumped fraction x 1e-5 (scripts in reference_checks/):

| | Kn 10 | Kn 2.5 |
|---|---|---|
| Solver, own 10 mm cells | 422 | 1764 |
| Solver, rate, drift and temperature averaged over EIRENE's 15 mm triangles (cells_eirene.py) | 408 | 1701 |
| EIRENE | 391 +- 6 | 1644 +- 7 |

- **About half is EIRENE's grid**: it holds the rate, drift and temperature constant per triangle, but keeps the exact collision
  positions. The solver on a conforming 15 mm mesh does not show this (421 at Kn 10), because its density is flat per cell too.
  The mapping to EIRENE's triangles goes by cell centre, so this number is approximate.
- **The other half (about 4 %) is not explained.**
- Ruled out: the rate EIRENE uses (RESN / RESDEN in run.log agrees with the formula within about 1 %, usedrate.py), the velocity
  after a collision (full Maxwellian with drift), the gate sources (300 K, no drift), noise in the averages.
- A finer triangle grid in one EIRENE run (e.g. Kn 2.5) would test the grid explanation directly.

## Second approach: discrete velocities, discontinuous Galerkin (collisions/dvm.py)
Same equation and boundaries, but swept cell by cell with a linear profile per triangle; Newton-GMRES. Pumped fraction:

| Kn | EIRENE | characteristics (4 mm mesh; Kn 10, 2.5: 7 mm) | DG, 15 mm | DG, 10 mm | time DG 15 mm, 1 core |
|---|---|---|---|---|---|
| 2.5 | +0.0164 | +0.0177 | +0.0177 | +0.0177 | 4 s |
| 1 | +0.0352 | +0.0387 | +0.0384 | +0.0385 | 2 s |
| 0.5 | queued | +0.0604 | +0.0604 | +0.0605 | 4 s |
| 0.25 | - | - | +0.0844 | +0.0846 | 9 s |
| 0.1 | not submitted | not finished in 10 min | +0.1115 | +0.1120 | 22 s |

(change against no collisions; each DG run starts from the Kn above it, so the times are for a scan, not for a single cold start)
- Two independent discretisations agree within 1 %, so the 7-10 % difference with EIRENE is not a discretisation error of the solver.
- Kn 0.1: GMRES needs up to 200 iterations per Newton step (the cap), particle balance only 4e-4. This is where GSIS should help.
- Without EIRENE at Kn 0.5 and 0.1 only the agreement between meshes and methods is shown there, not the accuracy.

## Baseline: free-molecular model at every Kn (reference_checks/free_molecular_baseline.py)
| Kn | pumped fraction against EIRENE | density rms (worst cell) |
|---|---|---|
| 30 | -0.3 % | 0.4 % (2 %) |
| 10 | -1.1 % | 0.9 % (4 %) |
| 5 | -2.2 % | 1.7 % (5 %) |
| 2.5 | -4.4 % | 3.1 % (8 %) |
| 1 | -8.9 % | not evaluated |

Better than the 20-40 % from the literature at Kn < 0.5: gas and walls are at the same temperature here.

## Third: fluid model with slip (collisions/fluid.py)
Isothermal Navier-Stokes with BGK viscosity, slip, and the kinetic jump condition at gates and pump. 1-5 s.
- Check: box with weak flow in dense gas, all fractions within 0.001 and density within 0.3 % of the DG solver (no shared transport code).
- The gate condition is derived for small net flux: with a 2:1 density difference between two fully open gates, a gate fraction is up to 18 % off.
- An early version failed above Kn 0.2 because of a wrong rule at shallow corners; it now runs up to Kn 1.5.

## Fourth: DG solver with fluid acceleration (collisions/synthetic.py, accelerate=True)
The idea of GSIS / diffusion synthetic acceleration, but as a preconditioner for GMRES: linear Stokes + heat equations estimate the error that is
left after a flight. The answer stays that of the kinetic solver. Unlike published GSIS, no kinetic stress or heat flux enters the fluid equations explicitly
(for a linear problem the two are the same: they are hidden in the residual, see 2026-12-24-gsis-and-fluid-models.md section 1).
- Linear test at 4 mean free paths per cell: 14-17 iterations, not converged after 250 without.
- Kn 0.1 on 15 mm: 2-3 s from Kn 0.25, 5 s from a cold start; without acceleration 22 s and a particle balance of only 5e-4 (now 1e-9).
- The stop criterion uses the estimated error, not the change per flight (which gave false convergence in dense gas).
- Limit: iterations rise when cells are many mean free paths wide (Kn 0.05 on 15 mm: about 70, on 7.5 mm: about 45). From a bad cold start it failed at 140; since cold starts
  begin from the collisionless solution it converges there too (box, weak flow, within 0.0012 of the fluid model).

## Comparison: pumped fraction
| Kn | EIRENE | DG + acceleration | free-molecular | fluid with slip |
|---|---|---|---|---|
| 10 | 0.3643 | 0.3649 (+0.2 %) | -1.1 % | - |
| 2.5 | 0.3769 | 0.3784 (+0.4 %) | -4.4 % | no solution |
| 1 | 0.3956 | 0.3992 (+0.9 %) | -8.9 % | 0.348 (-12 %) |
| 0.5 | queued | 0.4212 | -14 % * | 0.397 (-6 %) * |
| 0.25 | - | 0.4452 | -19 % * | 0.435 (-2 %) * |
| 0.1 | not submitted | 0.4725 | -24 % * | 0.469 (-1 %) * |

\* against the DG solver, since there is no EIRENE run yet. 15 mm mesh; 7.5 mm changes the DG values by at most 0.0003 (Kn 0.05: 0.0006).

| | DG + acceleration | characteristics | free-molecular | fluid with slip |
|---|---|---|---|---|
| Kn range | 10 to 0.05 tested | down to 0.5; 0.1 not finished in 10 min | above about 5 | below about 0.25 |
| Time per case | 2-9 s, 1 core | 6 s to 80 s | under 1 s once the view factors exist | 1-5 s |
| Deterministic | yes | yes | yes | yes |
| Returning molecules by speed and angle (EIRENE coupling) | yes, `result["gates"]` | not written out | yes | no, only n, u |

**Best so far: DG with acceleration.** The two simple models together leave an error of about 6-14 % between Kn 0.5 and 1.

## Coupling to EIRENE: gates (DG solver)
- In: any sum of Maxwellians per gate, with temperature and drift (as the view factor model). Out: per gate panel the returning flux by angle and
  in-plane speed, and the energy per molecule. The energy of a drift out of the plane is kept, its momentum is not.
- Check without collisions: same fractions as the view factor model within 0.002 (test, box, 1500 / 600 K with drift).
- Made-up hot inflow on the sub-divertor (1500 / 1000 K, drift about 600-700 m/s, Kn = 9e19 / n as before; reference_checks/hot_inflow.py):
  pumped 0.375 without collisions, 0.495 (Kn 2.5), 0.544 (1), 0.577 (0.5), 0.600 (0.25), 0.618 (0.1).
  Returning molecules carry the energy of gas at 687 / 488 K at Kn 1, 301 / 302 K without collisions.
- Resolution: 12 or 20 speeds 0.4949 / 0.4950 (Kn 2.5); 24 or 48 directions 0.5444 / 0.5445 (Kn 1). Balance 1e-4 with 12 speeds.
- Time 2-4 s per step down to Kn 0.25, 17 s at 0.1 (15 mm, one core, 24 directions).
- **Not checked against EIRENE.** BGK conducts heat wrongly (Prandtl number 1 instead of 2/3), so temperatures are less certain than fluxes.

## Shakhov model (DG solver, prandtl=2/3)
Same viscosity as BGK, heat conduction right (Prandtl number 2/3). Check in dense gas (reference_checks/heat_conduction.py): heat flux over
the BGK value 0.998 for BGK and 1.498 for Shakhov, expected 1 and 1.5.

Same made-up hot inflow as above, 15 mm, 24 directions, 12 speeds:
| Kn | pumped, BGK / Shakhov | mean pressure [Pa] | mean T [K] |
|---|---|---|---|
| 1 | 0.544 / 0.538 | 1.63 / 1.60 | 475 / 457 |
| 0.5 | 0.577 / 0.575 | 3.42 / 3.37 | 528 / 501 |
| 0.25 | 0.600 / 0.602 | 7.10 / 7.03 | 591 / 555 |

With 300 K inflow without drift (15 mm, 24 directions) the pumped fraction changes less:
| Kn | BGK | Shakhov |
|---|---|---|
| 2.5 | 0.37832 | 0.37993 |
| 1 | 0.39905 | 0.40028 |
| 0.5 | 0.42111 | 0.42174 |

BGK is good enough for the pumped flux in this case (gas and walls near 300 K), **not for hot inflow** (corrected 2026-12-25, see the full regime audit); use Shakhov for temperatures near 300 K. EIRENE itself uses BGK, so compare with prandtl=1.

## Walls at 812 K, inflow at 300 K (reference_checks/hot_walls.py)
Pumped fraction, BGK unless noted, 15 mm, 24 directions, 12 speeds, 0.5-2 s on 2 cores. 7.5 mm, 48 directions and 20 speeds change it by at most 0.0004.
| Kn | walls 300 K | walls 812 K, gates send back at 300 K | same, Shakhov | walls 812 K, gates send back at 812 K | same, Shakhov |
|---|---|---|---|---|---|
| no collisions | 0.3604 | 0.3604 | | 0.3604 | |
| 2.5 | 0.3783 | 0.3281 | 0.3354 | 0.3442 | 0.3482 |
| 0.5 | 0.4211 | 0.3164 | 0.3256 | 0.3481 | 0.3529 |

Hot walls turn the effect of collisions around: the pump gets less instead of more. What the gates send back (T_reflect) and the
collision model (BGK or Shakhov) then matter as well. Not checked against EIRENE.

## EIRENE's cells at lower Kn (reference_checks/cells_extract.py, then cells_eirene.py)
Change of the pumped fraction by collisions, x1e5. EIRENE at Kn 0.5 is finished (201 iterations, first 40 left out): pumped 0.41366, gates 0.31394 / 0.27240,
error of the mean 0.00003; DG 0.4212 / 0.31095 / 0.26785, so 1.8 % more pumped.
| Kn | characteristics, 10 mm | same, rate and Maxwellian averaged over EIRENE's 15 mm cells | EIRENE |
|---|---|---|---|
| 2.5 | 1764 | 1700 | 1644 |
| 1 | 3785 | 3589 | 3522 |
| 0.5 | 5849 | 5394 | 5324 |

So at low Kn EIRENE's own cells are too coarse to be the reference: half of the gap at Kn 2.5, three quarters at Kn 1, almost 90 % at Kn 0.5.

## Predictions for two EIRENE runs, made before they ran (predict_hot_cases.py)
Gate density 3.6e19 (Kn 2.5), 10 mm, 48 directions, 16 speeds. Compare with BGK; EIRENE uses BGK, and its cells will shift it a little.
- shielded_kn2p5_coll_hotwall (job 63355078): walls, pump and what the gates send back 812 K; inflow 300 K.
- shielded_kn2p5_coll_hotgas (job 63355079): all surfaces 300 K; inflow 1500 K, V (-500, -500) m/s at gate 1 and 1000 K, V (300, -500) at gate 2.

| Case | | pumped | gate 1 | gate 2 | mean n [1e19 m^-3] | mean T [K], by mass |
|---|---|---|---|---|---|---|
| hotwall | no collisions | 0.3606 | 0.3430 | 0.2965 | 2.197 | 723 |
| | **BGK** | **0.3441** | **0.3549** | **0.3010** | **2.055** | **750** |
| | Shakhov | 0.3482 | 0.3522 | 0.2996 | 2.069 | 750 |
| hotgas | no collisions | 0.3751 | 0.3551 | 0.2698 | 10.51 | 361 |
| | **BGK** | **0.4949** | **0.2698** | **0.2353** | **10.77** | **410** |
| | Shakhov | 0.4815 | 0.2783 | 0.2403 | 10.69 | 405 |

## Dense, hot inflow: solver made robust
A cold start with hot inflow could wander off (Kn 0.5: 4466 sweeps, 62 s). Two changes, neither of which changes the answer:
steps are accepted on the estimated error instead of the residual (natural monotonicity test), and the accelerator now has heat and
momentum carried by the flow and the local temperature. Hot inflow (reference_checks/hot_inflow.py), 15 mm, 2 cores, four runs side by side:
| Kn | sweeps before | sweeps now | time now [s] |
|---|---|---|---|
| 2.5 | 63 | 66 | 2.8 |
| 0.5 | 4466 (from a cold start) | 166 | 4.7 |
| 0.1 | 2566 (first change only) | 508 | 10.3 |
| 0.05 | failed (first change only) | 869 | 16.6 |

300 K inflow stays at 2-3 s down to Kn 0.05, same fractions as before.

## Coupling to EIRENE: first idea, through input files only (no change to the Eirene module)
Once the hot cases agree. Replace the sub-divertor in EIRENE by its gates:
1. EIRENE runs the plasma side with gates that absorb everything; out: flux, temperature and drift of the D2 that reaches each gate.
2. The reduced model takes that as inflow; out: the flux, temperature and drift that returns through each gate, and the pumped flux.
3. The return is a Maxwellian source on each gate in EIRENE (as strata 8 and 9 in the present cases). Repeat until nothing changes.
First test of step 3 (reference_checks/return_maxwellian.py, hot inflow, no collisions to Kn 0.5): next to one Maxwellian at rest with the same energy,
the returning molecules have a mean normal speed 1-7 % lower and a sideways speed of 4-12 %. So a Maxwellian per gate is reasonable.
Their flux is not even along gate 1 (0.7 to 1.95 times the mean at Kn 0.5; gate 2 0.8 to 1.4): split a gate into a few pieces.
JET's SOLPS-DSMC coupling needed two rounds (scout-fusion.md). To find out: how good one Maxwellian per gate is for the returning
molecules (dvm.py gives the full distribution), what EIRENE can print about the arriving ones, atoms and D+ at the gates.

## The two EIRENE runs against the predictions (compare_hot_cases.py)
Both 51 iterations. Left out and errors (correlation between iterations included) from 2026-12-24-bgk-background-convergence.md: hotwall 10, +-0.00005; hotgas 35,
+-0.0002 (temperature settles slowly; with only 15 left out the pumped fraction came out at 0.4908). Mean n and T are from the last iteration.
| Case | | pumped | gate 1 | gate 2 | mean n [m^-3] | mean T [K] |
|---|---|---|---|---|---|---|
| hotwall | EIRENE | 0.3439 | 0.3550 | 0.3011 | 2.030e19 | 755 |
| | predicted (BGK) | 0.3441 | 0.3549 | 0.3010 | 2.055e19 | 750 |
| hotgas | EIRENE | 0.4904 | 0.2721 | 0.2375 | 1.072e20 | 406 |
| | predicted (BGK) | 0.4949 | 0.2698 | 0.2353 | 1.077e20 | 410 |

EIRENE confirms that collisions lower the pumped fraction with hot walls (0.3605 to 0.3439) and raise it strongly with hot inflow (first iteration, without
collisions, 0.3747, to 0.4904). Predicted change: -0.0165 against -0.0166, and +0.120 against +0.116 (4 % too large). The differences in mean
density are mostly not real: the EIRENE side of that average leaves out 36 cells cut by the walls and gates. Totals from run.log differ from the model by only +0.17 %
(no collisions), -0.20 % (hot walls) and +0.24 % (hot gas) (reviewer).

All eight EIRENE runs with collisions have a converged BGK background (separate check, note above). Corrections to earlier statements here: Kn 0.5 needs about 35
iterations, not 10, and the error of the mean at Kn 2.5 and Kn 1 is 0.0001, not 0.00005. The differences with this solver are far larger than that.

## EIRENE's cells in the nonlinear solver (reference_checks/cells_nonlinear.py)
Two properties of EIRENE's mesh, put into the solver (mesh 8 mm). Pumped fraction, difference with EIRENE x1e-5:
| Case | EIRENE | solver | + EIRENE's cells | + cells cut by the gates |
|---|---|---|---|---|
| Kn 2.5 | 0.3769 +- 0.0001 | 133 | 47 | 22 |
| Kn 1 | 0.3957 +- 0.0001 | 326 | 49 | 4 |
| Kn 0.5 | 0.41366 +- 0.00004 | 738 | 51 | -7 |
| 2.5 hot walls | 0.34393 +- 0.00005 | 13 | -13 | 17 |
| 2.5 hot gas | 0.4904 +- 0.0002 | 447 | 170 | -20 |

- EIRENE's cells: rate, flow and temperature averaged over its 15 mm triangles; molecules still restart where they collided.
- Cut cells (found by the reviewer, seen in fort.46): 29 cells are cut by the gates. EIRENE divides by their full volume while only about 65 % has gas, so density and rate there are too low.
- So the whole gap is EIRENE's mesh, and the solver solves the BGK equation to about 0.0002 (corrected 2026-12-25: this says nothing about how well BGK describes D2). This replaces the linearised estimate (1/2, 3/4, 90 % of the gap).
  It is a model of EIRENE's averaging: an EIRENE run on a finer mesh with edges along the gates would prove it directly.
- EIRENE's higher rate above 1160 K changes nothing here: the hottest cell is about 880 K.

## Next
1. Done: EIRENE at Kn 0.5. Kn 0.1 only with a finer EIRENE mesh: the mean free path is 4.5 mm there, the cells 15 mm.
2. Done: the two hot EIRENE runs agree with the predictions.
3. Integral equation: tried (branch av/integral-equation, note 2026-12-24-integral-equation.md there). Several times slower than DG at the same accuracy, and off below Kn 1. Stopped, unless the review finds otherwise.
4. Coupling idea above: test the single-Maxwellian return, look up EIRENE's output at a surface.
5. Momentum of a drift out of the plane (a third velocity moment).
