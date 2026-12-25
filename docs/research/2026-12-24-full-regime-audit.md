# Audit: D2 from free molecular to fluid, is it in place and is it accurate? (2026-12-24)

**[R]** run by the auditor, **[N]** taken from notes or messages, **[P]** read in a paper. Scripts: `reference_checks/audit_*.py`. Times come from a loaded node.
Kn is the *nominal* one, n = 9e19/Kn at the gates. The real mean free path / 45 mm (from the viscosity in the model, at the mean density and temperature) at 300 K is
0.56 / 0.27 / 0.050 / 0.0048 at Kn 1 / 0.5 / 0.1 / 0.01; with hot walls 2.3-2.9 times, with hot inflow 0.4-0.7 times that.

## Answer
| Part (nominal Kn) | Working model? | Error against EIRENE | Independent evidence without EIRENE | Real D2 |
|---|---|---|---|---|
| Free molecular (inf to 30) | **yes**, view factors and dvm | pumped 0.03 % | view factor model = dvm | exact without collisions |
| Transitional (30 to 0.5) | **yes**, dvm | pumped 0.03-1.8 %, all or nearly all explained by EIRENE's cells | channel flow [P] within 0.5-1 % | 300 K: about 3 % at Kn 1 (rate); hot gas: **no** |
| Near-fluid (0.5 to 0.05) | **yes**, dvm; fluid.py within 1-6 % | **never compared** | channel flow [P] within 0.01-0.1 % | not tested |
| Fluid (0.05 to 0.01) | **yes** at 300 K and with hot walls; hot inflow stops at 0.05 (15 mm) | **never compared** | slip limit within 0.3-0.6 %; fluid model (weak flow) | not tested |

The numerics are in place over the whole range. The weak spot is the **collision model when hot D2 enters cold gas**: there agreement with EIRENE is not agreement with real D2.

## 1. Convergence and time (dvm, 15 mm, 48 directions, 12 speeds, each Kn started from the one above) [R]
| Kn | 300 K: pumped, time | walls 812 K | hot inflow (1500/1000 K, drift) |
|---|---|---|---|
| 100 | 0.3611, 4 s | 0.3596, 8 s | 0.3835, 4 s |
| 10 | 0.3649, 1 s | 0.3525, 2 s | 0.4289, 1 s |
| 1 | 0.3992, 0.6 s | 0.3431, 0.9 s | 0.5445, 0.9 s |
| 0.1 | 0.4725, 0.9 s | 0.3822, 0.8 s | 0.6184, 3 s |
| 0.05 | 0.4867, 1.5 s | 0.4000, 0.9 s | 0.6250, 7 s |
| 0.02 | 0.4971, 9 s | 0.4193, 1.7 s | **fails** (Newton) after 46 s |
| 0.01 | 0.4999, 18 s | 0.4294, 4 s | not reached |
| 0.005 | **fails** | not tried | not tried |

- Mesh 15 to 7.5 mm: at most 0.0006 (300 K, Kn 0.05), 0.0015 (300 K, Kn 0.01), 0.0003 (hot walls), 0.003 (hot inflow, Kn 0.1 and 0.05).
- 96 directions and 20 speeds: 0.00005 (300 K, Kn 0.5 to 0.05). Hot cases: directions not varied below Kn 0.5.
- In thin gas the accelerator only costs time (184-369 sweeps at Kn 100).

## 2. Against EIRENE beyond the pumped fraction (10 mm; fort.44 and fort.46 are one iteration; cut cells left out) [R]
| Case | pumped, dvm - EIRENE | same, EIRENE's cells copied in | density rms | flow rms (of) | T rms | flux per surface, rms / worst |
|---|---|---|---|---|---|---|
| no collisions | +0.0001 | | 0.09 % | 1.0 (111) m/s | 0.1 K | 0.2 / 0.6 % |
| Kn 30 (7.5 mm) | +0.0001 | +0.00003 | 0.2 % | 1.6 (112) | 0.5 K | 0.2 / 1.0 % |
| Kn 10 (7.5 mm) | +0.0004 | +0.0001 | 0.3 % | 1.6 (112) | 0.5 K | 0.3 / 1.3 % |
| Kn 5 (7.5 mm) | +0.0007 | +0.0001 | 0.2 % | 1.5 (114) | 0.4 K | 0.2 / 0.9 % |
| Kn 2.5 | +0.0014 | +0.0003 | 0.5 % | 1.6 (116) | 0.4 K | 0.6 / 1.6 % |
| Kn 1 | +0.0034 | +0.0000 | 0.8 % | 1.9 (121) | 0.4 K | 1.0 / 2.4 % |
| Kn 0.5 | +0.0074 | -0.0004 | 1.3 % | 2.8 (126) | 0.4 K | 1.6 / 3.6 % |
| 2.5 hot walls | +0.0002 | +0.0001 | 0.3 % | 2.7 (174) | 1.4 K | 0.3 / 0.8 % |
| 2.5 hot inflow | +0.0045 | +0.0001 | 0.6 % | 2.9 (195) | 1.8 K | 0.9 / 3.2 % |

- The noise of one iteration is 0.23 % in density, 1.6 m/s, about 1 K [N]: most field differences are at that level. With EIRENE's cells copied in, Kn 0.5 falls to 0.4 % (density and flux).
- "EIRENE's cells explain the gap" holds in all eight cases, for fractions, fields and fluxes, without a fitted number. It stays a model of EIRENE's error, made with our own solver.

## 3. Published benchmarks (not JT-60SA, not EIRENE) [R], values from Sharipov & Seleznev 1998 [P]
| Test | delta (0.89 height / mean free path) | dvm error | fluid.py error |
|---|---|---|---|
| Long channel, pressure (BGK) | 0.1 / 0.5 / 1 / 2 / 5 / 10 | -2.4 / -0.5 / -0.4 / -0.1 / 0.00 / 0.00 % | no solution / -31 / -23 / -15 / -7 / -3 % |
| same, against the slip limit | 50 / 100 | -0.3 / -0.6 % (cells of 7 and 14 mean free paths) | +0.4 / +0.4 % |
| Thermal creep, BGK and Shakhov | 1 / 10 | +0.3 to +0.4 / -0.8 to -1.0 % | - |
| Heat along the channel, BGK and Shakhov | 1 / 10 | -0.6 to -0.8 / within 0.1 % | - |
| Short channel between reservoirs, L/a 1 | 0 / 1 / 4 | -0.2 / -2.0 / +1.7 % (reservoir 14 a); up to -5.4 % with 6 a | - |

The value at delta 0.1 is limited by the directions in a very long, narrow channel. The short channel still depends on the reservoir size, so it shows agreement within about 2 %, no better.

## 4. Fluid end: dvm against Navier-Stokes with slip (sub-divertor, 10 mm) [R]
| | Kn 1 | 0.5 | 0.25 | 0.1 | 0.05 | 0.02 |
|---|---|---|---|---|---|---|
| Real case: pumped flux | -13 % | -6 % | -2.5 % | -0.8 % | -0.4 % | -0.2 % |
| density rms / flow rms | 7 / 12 % | 3 / 7 % | 1.9 / 5 % | 2.1 / 4 % | 2.4 / 4 % | 2.8 / 5 % |
| Weak flow: net flow through gate 2 | -10 % | -5 % | -3 % | -1.6 % | -1.4 % | |
| density rms / flow rms | 0.6 / 6 % | 0.2 / 4 % | 0.1 / 2 % | 0.1 / 1 % | 0.1 / 2 % | |

- With weak flow the two meet. In the real case the density error **grows** again below Kn 0.25: fluid.py is isothermal (dvm: 273-303 K) and its gate condition holds for small net flow only (here up to
  Mach 0.4). So fluid.py is usable below about Kn 0.25 for the pumped flux, not for fields; dvm covers its range at similar cost.

## 5. Physics: BGK, Shakhov and real collisions [R]
Reference: DSMC (Bird's method, own implementation, binary collisions, same viscosity as EIRENE's rate). Without collisions it gives 0.3600 +- 0.0003, dvm 0.3607 on that mesh: trust it to about 0.001.
Pumped fraction:
| Case | no collisions | BGK (= EIRENE's model) | Shakhov | **DSMC** | DSMC, viscosity of D2 |
|---|---|---|---|---|---|
| 300 K, Kn 1 | 0.3605 | 0.3990 | 0.4004 | **0.3973** | **0.3881** |
| walls 812 K, Kn 0.5 | 0.3606 | 0.3482 | 0.3530 | **0.3510** | |
| hot inflow, Kn 2.5 | 0.3751 | 0.4949 | 0.4815 | **0.4795** | |
| D2 from the walls at 300 K + 12 % at 2900 K | 0.2990 | 0.3148 | 0.3044 | **0.3021** | 0.3039 |
| same, 12 % at 20 000 K | 0.2990 | 0.3377 | 0.2736 | **0.2993** | 0.3071 |

- **Shakhov is nearer than BGK** for hot inflow and for 2900 K gas in cold gas. BGK makes the effect of collisions there 5 times too strong (0.0158 against 0.0031; about 4 times with the tabulated cross section, see the last section). EIRENE (0.3167) has the same error.
- **At 20 000 K neither works**: +0.038 and -0.026, where real collisions change the pumped fraction almost nothing (corrected 2026-12-25: they do change the rest, gate 1 from 0.353 to 0.375 and the density by 13 %). Shakhov's density is 15 % too low. The target distribution of Shakhov is negative for 0.5 % of the gas
  (6 % in the worst cell) there, against 0.02 % (0.8 %) at 2900 K and under 0.01 % in the hot inflow case.
- The measured D2 coming down is 80 % cold and 20 % hot, with a mean of 13 eV for the hot part [N]. That lies beyond the last row.
- Published: Shakhov and ES-BGK are within about 10 % of DSMC for heat flux and shear between plates, 1-5000 K (Ambrus et al. 2020, arXiv 1909.11552, conclusions read [P]). No paper found on a hot minority in cold gas.
- **Rate**: EIRENE's gives 9.2 uPa s at 300 K, D2 has about 12.6 (search snippet and memory). The two agree near 812 K, EIRENE's is 11 % high at 1160 K. With the D2 value at 300 K BGK gives 0.3906 instead of
  0.3990 at Kn 1. A constant rate equals EIRENE's as long as *cells* stay below 1160 K, because EIRENE uses the cell temperature (xstel, fpath.f). They do, also with 20 000 K inflow (1015 K at most).
- **Expected to fail in any case, whatever the geometry**: a small fast group in slow gas (one relaxation rate for all speeds); heat in D2 with rotation (both models are for atoms: about 0.05 and 0.07 W/mK
  against 0.13-0.14 at 300 K, snippet); constant rate over a wide temperature range; strong shocks; above roughly 1 eV vibration and dissociation; mixtures with D or impurities.

## 6. Not fitted to JT-60SA?
| Number | Where | Set with a JT-60SA result? |
|---|---|---|
| rate 4.505e-16, Prandtl number 1 | moc.py, dvm.py | no: copied from EIRENE. **Right for comparing with EIRENE, wrong as default for real D2** |
| pump 0.3, 300 K walls, gate absorbance | arguments | case input |
| directions 48, speeds 12, tol, mesh | dvm.py | resolution; defaults chosen on this geometry. Check again elsewhere |
| Newton and GMRES limits, restart, detour at a quarter of the density | dvm.py | robustness only; partly found on our hot inflow case. No effect on a converged answer |
| speed grid 1.4 + 0.58 ln T, 5.6, switch at 8 | dvm.py | fitted to moments of Maxwellians, not to a case |
| slip 1.016, jump 2.132, temperature jump 1.302 / Pr | synthetic.py, fluid.py | published; in synthetic.py no effect on the answer, in fluid.py physics |
| corner rule 0.3; floors 1e-6, 0.05 | fluid.py, synthetic.py | 0.3 was added after a failure at shallow corners, very likely ours. It can shift fluid.py, not dvm |
| surface numbers, 3 mm match, temperatures 200-20 000 K, share 1e-3 | coupling.py | the numbers are JT-60SA specific; the 20 000 K limit is **too low** for the measured gas |
| tolerances 1e-9 to 1e-15, 16 and 64 points | radiosity/ | no |

No number was fitted to an EIRENE result. What *is* tied to JT-60SA is the evidence: apart from section 3 and box tests, everything was tested in one geometry.

## 7. Gaps, ranked
1. **Hot D2 in cold gas: no valid collision model.** Now: use `prandtl=2/3` for real D2 up to about 3000 K (not for the measured inflow of JT-60SA: 17 % too little pumping) and do not trust either model above. Then literature on models with separate groups (hot and cold
   as two species, or first collisions treated apart). Check the DSMC here with a public code (SPARTA) and the measured spectrum. No EIRENE run can answer this: EIRENE is BGK.
2. **Viscosity of real D2.** 3 % of the pumped flux at Kn 1. A rate that follows the measured viscosity: one argument at one temperature, a small change for rate(T).
3. **EIRENE on a finer mesh, one run.** Copy of shielded_kn0p5_coll, sub-divertor triangles of 5 mm with edges along the gates, 201 iterations. Expected 0.421 instead of 0.4137. The present run took 1.2 h on
   96 cores (from run.log); guess 1.5-2 times that. Below Kn 0.25 not worth it (cells under 2 mm, more and more iterations).
4. **Missing benchmarks, by value for ITER and DEMO (10-45 Pa, 300 K: nominal Kn 0.04-0.008 on 45 mm; hot D2 coming in):** (a) heat between plates with a large temperature ratio against DSMC;
   (b) slit or short channel with a large pressure ratio, dense gas (near-sonic flow is tested nowhere); (c) D2 with rotation; (d) cavity for dvm (only the older moc.py has it).
5. **Hot inflow below Kn 0.05**: Newton fails on 15 mm. First try a finer mesh and smaller steps in Kn.
6. A second geometry in the standard tests, and the channel benchmark as a pytest (about 10 s).

## 8. Bugs and corrections
- Overflow with very hot inflow (NaN without a message): reproduced at 7000 K; fixed in eabaa94 during the audit. Hot walls, hot inflow and Kn 1 give the same five digits after the fix.
- `audit_regime.py hotgas 0.015 48 12 1 scan 100 30 10 5 2.5 1 0.5 0.25 0.1 0.05 0.02` and `cold ... 0.01 0.005` end with "start from a solution at higher Kn", although that was done: misleading message.
- The main note says "BGK is good enough for the pumped flux here" for the hot inflow. Section 5 contradicts that: 3 % high at Kn 2.5.
- The main note says the solver "itself is right to about 0.0002". That is agreement with EIRENE after copying its mesh errors, not accuracy for D2.

## 9. Not checked
EIRENE below Kn 0.5 (no runs); DSMC below Kn 0.5; DSMC cell size for hot walls and hot inflow (10 mm, or 15 and 10 mm); ES-BGK; the measured hot spectrum; other pump and gate values. The DSMC code is new and unreviewed.

## Real viscosity of D2 (added 2026-12-25, collisions/gas.py; not reviewed) [R]
Pumped fraction, sub-divertor, 15 mm, inflow 300 K, Kn = 9e19 / n:
| Kn, walls | EIRENE's BGK | BGK, viscosity of D2 | Shakhov, viscosity of D2 |
|---|---|---|---|
| 10, 300 K | 0.3649 | 0.3637 | 0.3645 |
| 2.5, 300 K | 0.3784 | 0.3737 | 0.3753 |
| 1, 300 K | 0.3992 | 0.3907 | 0.3921 |
| 0.3, 300 K | 0.4390 | 0.4277 | 0.4282 |
| 0.05, 300 K | 0.4867 | 0.4808 | 0.4804 |
| 1, 812 K | 0.3185 | 0.3204 | 0.3294 |

EIRENE's rate gives too low a viscosity at 300 K: up to 2.6 % too much pumping (Kn 0.3). With walls at 812 K the heat conduction matters more than the viscosity (+3 %).
The audit's DSMC with the viscosity of D2 gives 0.3881 at Kn 1, 300 K.

## Slit into vacuum (added 2026-12-25, audit_slit.py; reviewed) [R]
Strong flow near the speed of sound, tested nowhere before. W = flow relative to free molecular, delta = 20. Published 1.535: DSMC, hard spheres (Sharipov & Kozak 2009, quoted in arXiv 1808.03801 [S]).
| outer boundary at | 5 a | 10 a | 20 a | extrapolated (error ~ 1/distance) |
|---|---|---|---|---|
| W, BGK with the viscosity of hard spheres | 1.476 | 1.511 | 1.529 | **1.546** (+0.7 %) |
- No collisions: 0.9997 (exact: 1). Mesh at the lip 0.15 / 0.1 / 0.08 a: 1.508 / 1.511 / 1.512. Twice the directions +0.001, 20 instead of 12 speeds 0.000. The vacuum side holds 0.1 % of the density.
- The distance of the outer boundary in the published run is not known to us, so read it as: 1.511 to 1.546 depending on that distance, published about 1.535. The reviewer's own run at 40 a gives 1.537, as the extrapolation predicts.
- Two errors in the solver came out: it restarted without end when a cell in the near-vacuum had a negative density (now stops), and it could not solve that case. Cure: the limiter of Zhang & Shu (2010), which keeps the averages.
- Shakhov finds no solution next to the vacuum. Open.

## Judged again with the measured cross section (reviewer, 2026-12-25; its DSMC uses the table of Phelps 1990 and the H2-H2 potential)
| Pumped, Kn 1 | no collisions | BGK, EIRENE | BGK, D2 | Shakhov, D2 | DSMC |
|---|---|---|---|---|---|
| measured inflow of the test case | 0.2971 | 0.3104 | 0.3075 | 0.2443 | **0.2943 +- 0.0006** |
| 12 % at 2900 K | 0.3004 | 0.3160 | 0.3132 | 0.3031 | **0.3045 +- 0.0003** |
| 12 % at 20 000 K | 0.3004 | 0.3388 | 0.3351 | 0.2726 | **0.3052 +- 0.0002** |
| hot inflow, Kn 2.5 | 0.3753 | 0.4950 | 0.4865 | 0.4718 | **0.4677 +- 0.0004** |
| 300 K | 0.3607 | 0.3990 | 0.3905 | 0.3920 | **0.3866 +- 0.0003** |

- The "vhs" column above has 1.5-4 times too many collisions above 10 eV: do not use it for the hot cases.
- For the measured inflow BGK pumps 5-6 % too much and changes the pumping in the wrong direction; Shakhov 17 % too little. EIRENE uses BGK. No model in the repository is right there yet.
- The "below" rows used an input file that was overwritten later (0.2990 is now 0.3004 without collisions). A copy of today's input is in hot_molecules/below.json.
- The cross section between 1 and 1000 eV is an interpolation in the source, not a measurement.

## Hot gas as a gas of its own (added 2026-12-25, collisions/hot.py, thin_limit.py; not reviewed) [R]
Hot inflow until its first wall hit = gas 1; the rest and all that the walls re-emit = gas 2. Between them the pairwise BGK model of Bobylev et al. (2018) with the cross section of Phelps. Nothing fitted.
| Pumped, Kn 1, 15 mm | BGK, D2 | hot part free, cold Shakhov | two gases, cold BGK | **two gases, cold Shakhov** | DSMC (tabulated cross section) |
|---|---|---|---|---|---|
| 12 % at 2900 K | 0.3133 (+2.9 %) | 0.2902 (-4.7 %) | 0.3074 (+1.0 %) | **0.3052 (+0.2 %)** | 0.3045 |
| 12 % at 20 000 K | 0.3351 (+9.8 %) | 0.2902 (-4.9 %) | 0.3118 (+2.2 %) | **0.2988 (-2.1 %)** | 0.3052 |
| measured inflow | 0.3117 (+5.9 %) | 0.2939 (-0.1 %) | 0.2991 (+1.6 %) | **0.2894 (-1.7 %)** | 0.2943 |
| measured, up gate 1 / 2 | 0.362 / 0.327 | 0.374 / 0.332 | 0.370 / 0.331 | 0.376 / 0.335 | 0.373 / 0.333 |

- Pumped fraction: from up to 10 % off to about 2 % in these three cases (up to 3.2 % in the wider set below; corrected 2026-12-25 11:26). Hot limit 2000 or 12 000 K: 0.2894 / 0.2889. About 20 s.
- The free-flight limit is right for the measured inflow, but 5 % low in the other two: its agreement there must not be read as general.
- What is left: a struck cold molecule (thousands of K) joins the cold gas and heats all of it at its next collision. BGK and Shakhov in the cold gas err on opposite sides. Do not average them: that would be tuning.
- Not for dense gas (ITER, DEMO): in the slab the two-gas model has 24 % density error at tau 20. The energy groups of the hot molecules note reach 1.8 % there, with other errors left.
- Only one geometry and Kn 1 so far, and the DSMC itself is still in review.
- Phelps' cross section with isotropic scattering gives a viscosity 28 % too high at 300 K; used only among hot molecules.

### The same models in more cases (hot_dsmc.py: own particle simulation with cross_section.json; walls 300 K, open gates; not reviewed)
Error against DSMC: pumped / rms of the density. DSMC noise 0.1 % of the pumped fraction. "Share" is of the inflow.
| Case | no collisions | BGK, D2 | two gases, cold Shakhov | two gases, cold BGK |
|---|---|---|---|---|
| JT-60SA, Kn 1, all 300 K | -5.5 / 3.8 % | +0.8 / 0.9 % | +1.3 / 1.1 % | +0.8 / 0.9 % |
| Kn 1, 2 % at 20 000 K | -5.4 / 3.4 % | +1.1 / 2.8 % | +0.5 / 0.9 % | +0.8 / 1.4 % |
| Kn 1, 12 % at 20 000 K | -6.3 / 3.5 % | +2.5 / 11.5 % | -3.2 / 6.9 % | +0.2 / 7.5 % |
| Kn 3, 12 % at 20 000 K | -2.2 / 1.3 % | +1.0 / 5.4 % | -0.9 / 1.5 % | +0.1 / 1.6 % |
| Kn 0.3, 12 % at 20 000 K | -15.2 / 20.3 % | +3.5 / 16.1 % | -1.8 / 12.4 % | +0.3 / 15.7 % |
| Kn 1, 30 % at 3000 K | -10.7 / 5.5 % | +5.0 / 3.8 % | +1.1 / 2.1 % | +1.8 / 3.1 % |
| step.toml (0.4 m), Kn 1, 12 % at 20 000 K | -2.8 / 13.1 % | +3.3 / 18.4 % | -2.8 / **12.5 %** | +0.1 / **14.3 %** |

- The two-gas model has a smaller density error than BGK in every case with hot gas (corrected after review: not always a better pumped fraction, -3.2 against +2.5 % with 12 % at 20 000 K), but is **not good enough in general**. Its density can even be worse than with no collisions at all (6.9 against 3.5 %). In short: with much hot gas, or a room many free paths wide, the density is 7-14 % off. The cold gas gets too hot (+26 to +89 K).
- That is the known fault: a struck cold molecule joins the cold gas and heats all of it at its next collision. "Cold BGK" gives the better pumped fraction, but not the better density: two errors that cancel, no reason to choose it.
- In dense gas the same (slab at tau 20: 24 %). So a model with more than one hot group is needed for a general answer.

## Heat between plates at a temperature ratio of 7 (added 2026-12-25, audit_plates.py; not reviewed) [R]
Published: Ambrus, Sharipov & Sofonea, arXiv 1909.11552, Fig. 4, read from the drawing commands in the PDF: DSMC with ab initio forces for helium, and their own Shakhov solution [P].
| delta | ours, Shakhov | published Shakhov | published DSMC | ours, BGK (EIRENE's model), against DSMC |
|---|---|---|---|---|
| 10 (16 cells over the height) | 0.1237 | 0.1243 (-0.5 %) | 0.1236 (+0.1 %) | -26 % |
| 1 | 0.3191 | 0.3196 (-0.2 %) | 0.3097 (+3.0 %) | -7.9 % |
| 0.1 | 0.3990 | 0.3983 (+0.2 %) | 0.3941 (+1.2 %) | - |

- The solver is right for heat with large temperature differences; what is left (up to 3 %) is the Shakhov model itself.
- This is a noble gas. D2 also carries heat in its rotation: not in any model here. Lead: Frezzotti and others (Politecnico di Milano) compare the models of Holway, Rykov and Andries with DSMC for polyatomic gas between plates [S].

## ES-BGK as a third model (added 2026-12-25, dvm.solve(prandtl=2/3, es=True); not reviewed) [R]
Holway 1966: the target is a Gaussian with the measured stresses, so it can never be negative (Shakhov's can). Same viscosity and heat conduction.
| Heat between plates, delta | ours, ES-BGK | published ES-BGK | published DSMC | Shakhov against DSMC |
|---|---|---|---|---|
| 10 (8 cells) | 0.1218 | 0.1228 (-0.8 %) | 0.1236 (-1.5 %) | +0.1 % (16 cells) |
| 1 | 0.3140 | 0.3144 (-0.1 %) | 0.3097 (+1.4 %) | +3.0 % |
| 0.1 | 0.3982 | 0.3970 (+0.3 %) | 0.3941 (+1.0 %) | +1.2 % |

- Slit into vacuum at delta 20, outer distance 10 a: W = 1.520 (BGK 1.508 on the same mesh); Shakhov finds no solution there. At delta 1 ES-BGK finds none either: open.
- ES-BGK is nearer to DSMC in the transitional regime, Shakhov in denser gas. It has one target as well, so it does not cure hot D2 in cold gas by itself.

## D2 at 300 K against particle simulation (hot_dsmc.py, cross_section.json; not reviewed) [R]
| | no collisions | BGK, D2 | Shakhov, D2 |
|---|---|---|---|
| JT-60SA, Kn 3 | -1.6 / 1.2 % | +0.4 / 0.5 % | +0.9 / 0.7 % |
| Kn 1 | -5.5 / 3.8 % | +0.8 / 0.9 % | +1.3 / 1.1 % |
| step.toml, Kn 0.3 | -4.4 / 2.4 % | +0.6 / 0.7 % | +0.8 / 0.6 % |

Pumped / rms density. The viscosity of the simulated gas is about 5 % above the measured one that the models use, which explains part of the plus.
JT-60SA at Kn 0.3, long enough: no collisions -13.7 / 10.0 %, BGK +1.5 / 1.4 %, Shakhov +1.8 / 1.3 %, ES-BGK +2.2 / 1.7 %. (A first run at Kn 0.1 was too short: only 82 % came out of what went in; its numbers do not count.)

**Why are all models a little high?** Not the gas: with the simulated gas's own cross section in the models (same_gas.py) the differences change by only 0.1-0.4 % at 300 K. Next suspect: the size of the cells of the simulation (12 mm against a free path of 13 mm at Kn 0.3). Being tested.

### ES-BGK with hot gas (same cases as above; pumped / rms density against DSMC)
| Case | BGK, one gas | two gases, Shakhov | two gases, BGK | ES-BGK, one gas | **two gases, ES-BGK** |
|---|---|---|---|---|---|
| Kn 1, 2 % at 20 000 K | +1.1 / 2.8 % | +0.5 / 0.9 % | +0.8 / 1.4 % | +2.6 / 1.6 % | **+2.0 / 0.9 %** |
| Kn 1, 12 % at 20 000 K | +2.5 / 11.5 % | -3.2 / 6.9 % | +0.2 / 7.5 % | +5.1 / 6.2 % | **+2.1 / 4.1 %** |
| Kn 1, 30 % at 3000 K | +5.0 / 3.8 % | +1.1 / 2.1 % | +1.8 / 3.1 % | +5.1 / 3.8 % | **+2.5 / 1.9 %** |
| step.toml, 12 % at 20 000 K | +3.3 / 18.4 % | -2.8 / 12.5 % | +0.1 / 14.3 % | +5.0 / 10.0 % | **+1.5 / 8.9 %** |

- Two gases with ES-BGK has the smallest density error in all four, and its pumped fraction is always 1.5-2.5 % high, not sometimes high and sometimes low. Never a negative distribution. Best of what is published as it stands.
- Still not enough where much hot gas crosses a large room (8.9 %): needs more than one hot group.
- The reason for the constant +2 % is not known; about 1 % is there without hot gas too, part of it from the 5 % higher viscosity of the simulated gas.
- The three cases of the reviewer's DSMC, two gases with ES-BGK: measured inflow of the JT-60SA test case 0.2964 against 0.2943 (+0.7 %; gates 0.372 / 0.332 against 0.373 / 0.333), 2900 K 0.3051 against 0.3045 (+0.2 %),
  20 000 K 0.3095 against 0.3052 (+1.4 %). BGK with the viscosity of D2: +5.9, +2.9, +9.8 %.

## After the review of the two-gas model (2026-12-25 11:25)
- **Code confirmed:** pair target, rates, bookkeeping, and the energy that goes from hot to cold gas (equal to 1e-6). Now also a test; it fails if the target temperature is wrong. Plates benchmark and figure reading confirmed. ES-BGK itself is not reviewed yet.
- **Models and simulation did not use the same cross section below about 1 eV.** With one table in both (thin_limit.py with TABLE=1), two gases with ES-BGK, pumped against DSMC:
  measured inflow 0.2963 (+0.7 %), 2900 K 0.3073 (**+0.9 %, not +0.2 %**: that was partly two differences that cancelled), 20 000 K 0.3096 (+1.4 %).
- The simulation itself is uncertain by about 1 % of the pumped fraction near 3000 K: isotropic scattering cannot have both the right viscosity and the right exchange of momentum. Differences below 1 % say nothing.
- **Density, against no collisions at all:** two gases with ES-BGK 4.1 % against 3.5 % (Kn 1, 12 % at 20 000 K), 0.9 against 3.4 % (2 %), 1.9 against 5.5 % (30 % at 3000 K), 8.9 against 13.1 % (step.toml). So in one of the four cases leaving out all collisions gives the better density.
- Kn 0.3 with hot gas: the reviewer's finer simulation (7 mm) gives 0.2707 instead of 0.2692; use at most 7 mm there.

**D2 at 300 K down to Kn 0.1** (pumped / rms density against DSMC; JT-60SA, runs long enough, out/in 0.999-1.000):
| Kn | no collisions | BGK, D2 | Shakhov, D2 | ES-BGK, D2 |
|---|---|---|---|---|
| 3 | -1.6 / 1.2 % | +0.4 / 0.5 % | +0.9 / 0.7 % | +1.1 % pumped |
| 1 (cells of 7.5 mm: 0.2415, of 15 mm: 0.2416) | -5.5 / 3.8 % | +0.8 / 0.9 % | +1.3 / 1.1 % | - |
| 0.3 (cells of 12 mm) | -13.7 / 10.0 % | +1.5 / 1.4 % | +1.8 / 1.3 % | +2.2 / 1.7 % |
| 0.1 (cells of 7 mm) | -22.1 / 16.5 % | +1.9 / 2.1 % | +1.8 / 1.6 % | +2.1 / 1.8 % |

At Kn 1 the cells of the simulation are not the reason for the small plus. At Kn 0.3 and 0.1 they are as large as the free path or larger, which makes the simulated gas too viscous and lowers its pumping: finer cells needed there.
**Kn 0.3 with cells of 6 mm: 0.2657 instead of 0.2644, so BGK +1.0 / 1.1 %, Shakhov +1.3 / 1.0 %, ES-BGK +1.8 / 1.3 %.** So part of the plus at low Kn is the simulation. Kn 0.1 needs cells of about 2 mm: not done.

## Corrections after the review of 2026-12-25 12:20
- "Why are all models a little high? Not the gas ... reason not known": mostly the cells of our own particle simulation (error about linear in the cell size) and the 5 % lower viscosity rate of the simulated gas. See 2026-12-25-model-comparison.md, corrections.
- The free path at Kn 0.3 is 16-20 mm, not 13 mm. "Smallest density error in all four" was a tie at 2 % hot gas. "Best of what is published": for density with hot gas, not for pumping at 300 K.
- ES-BGK into vacuum at delta 1 does converge on another mesh (W = 1.141).

## Correction of two references (reviewer, 2026-12-25 13:50)
Repeated with the present inflow and cross_section.json: **measured inflow 0.2964 +- 0.0002** (above: 0.2943, from an older inflow), **20 000 K below the gates 0.3024 +- 0.0001** (above: 0.3052, from a cross section 1.3-2.7 times larger between 3 and 30 eV), 2900 K 0.3044 (0.3045).
With these, two gases with ES-BGK: 0.0, +2.4 and +0.9 % (above: +0.7, +1.4, +0.9). Every other percentage above against 0.2943 or 0.3052 shifts in the same way: subtract 0.7 for the measured inflow, add 0.9 for 20 000 K.
