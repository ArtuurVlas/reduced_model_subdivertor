# D atoms: bottleneck, regimes, and which method (2026-12-24)
Research only: no project code changed, no EIRENE run started. Marks:
**[measured]** from existing output or a scratch run; **[code]** source code or a formula in it; **[read]** source text read; **[slides]**; **[abstract]**; **[snippet]** search result only;
**[agent]** from the micro-macro/AFN note (`2026-12-24-micro-macro-afn.md`), sources and code not checked by me; **[note]** earlier note in this folder; **[own]** own reasoning or estimate.

## Answers
1. **Are atoms the bottleneck? Only partly.** Atoms take about 43-68 % of the tracing time and D2 32-57 %, **if histories are spread like the physical flux** (corrected 2026-12-25: run1-8 spend 99 % of their time on the puff and recombination strata, so their split is unknown). In the coupled production runs, tracing of all neutrals is only about 3-8 % of the wall time.
2. **Where are atoms collisional?** In the dense divertor plasma, through charge exchange (CX) with D+: mean free path 0.1-15 mm. Below the dome they fly almost freely in JT-60SA, but not in ITER or DEMO.
3. **GSIS for atoms? No, for a fixed plasma.** The problem is linear with one unknown per cell. One scalar diffusion equation as preconditioner does the job: 10-14 sweeps at every Kn tested. A full fluid solver (GSIS) stays useful for D2, and for D + D2 below an ITER/DEMO dome.
4. **Plan:** first measure the split directly, then a linear D solver on a fixed plasma, tested against EIRENE. Replacing atoms alone gains at most a factor 1.8-3 in tracing time (same condition as in 1), because the molecules remain.

## 1. Is it true? CPU split
**Coupled production runs** (run9, run10, run_fixed_reflection) [measured]
- 60000 steps in 22-24 h on 96 cores: 1.34-1.47 s per step, about 130 core-s.
- run10, last call: all strata together 5.7 CPU-s, about 0.06 s wall per step (largest 0.10 s). Only about 8000 histories per step.
- The rest is EIRENE start-up (0.35 s), collecting results, and B2.5. The logs that would separate these are gone.
- So with these settings a faster atom model hardly shortens a step. It can help by removing noise or allowing fewer or longer steps; not shown here.

**Fixed-plasma runs with many histories** (run1-8, 4.3e8 histories, 10 steps) [measured]
- 530 s (run1) to 1360 s (run8) per step on 96 cores; EIRENE is 99.98 % of that.
- Time per history: 44-200 us for the targets; volume recombination rises from 107 (run1) to 561 us (run8).
- EIRENE does not log D and D2 separately. I therefore counted events (cell crossings and collisions) from the output tallies. With 1.39 us per crossing and 1.92 us per collision this gives the measured flux-weighted times within 7 % [own, fitted to measured times].

| Run | D: plasma / gap / sub-divertor, % | D2: same, % |
|---|---|---|
| run1 (hottest of the series) | 59.5 / 7.5 / 1.1 | 23.7 / 3.7 / 4.6 |
| run3 | 51.3 / 5.0 / 0.6 | 36.8 / 3.3 / 3.0 |
| run5 | 45.1 / 3.8 / 0.5 | 44.7 / 3.3 / 2.7 |
| run8 (coldest) | 40.1 / 2.8 / 0.4 | 50.5 / 3.2 / 2.9 |
| run9, run10 (share of events) | 39, 37 in total | 61, 63 in total |
| run_fixed_reflection (thin, hot; real wall table) | 83 in total | 17 in total |

- In cold dense plasma D2 bouncing off D+ costs as much as CX of atoms (run10: 8.0e25 against 5.0e25 collisions/s). The sub-divertor is only 3-6 %.
- Limits: run1-10 use a fixed 10 % reflection, which makes too much D2; same cost assumed for D and D2; statistical weights ignored; shares hold if histories follow the physical flux.
- Literature agrees that molecules matter. In an ITER case the KU Leuven hybrid gains 12-74x with atoms only and 3-6x with molecules [agent]. KU Leuven slides: molecules become the bottleneck [snippet].
  Borodin 2022 [read]: the plasma side takes much less CPU than EIRENE, but the number of iterations is a main limit (recycling time scale 1/(1-R), steps of 1e-6 s or less for ITER/DEMO).

**Cheapest direct measurement (not started, needs the user's yes).** One fixed plasma (run1 and run8), 1-2 steps, about 1 % of the histories:
(a) one stratum at a time; (b) the same with atoms removed at birth, D2 kept; (c) CX off; (d) D2-D+ elastic off. Compare XMCT at equal NPTS. Whether (b)-(d) can be set by input alone was not tested.
Also keep `run.log` of one short coupled run: it holds the EIRENE time next to the B2.5 step time.

## 2. Regimes of real machines
Mean free path of an atom, plasma at the same temperature. Rates: HYDHEL 3.1.8 and AMJUEL 2.1.5 [code]; numbers [own calculation]. CX depends little on T:

| T [eV] | CX rate [m3/s] | CX, n = 1e19 | 1e20 | 1e21 | 1e22 | ionisation, 1e20 | ionisation, 1e21 |
|---|---|---|---|---|---|---|---|
| 1 | 0.9e-14 | 120 mm | 12 mm | 1.2 mm | 0.12 mm | 2 km | 46 m |
| 3 | 1.4e-14 | 137 mm | 14 mm | 1.4 mm | 0.14 mm | 530 mm | 24 mm |
| 10 | 2.2e-14 | 158 mm | 16 mm | 1.6 mm | 0.16 mm | 30 mm | 2 mm |
| 100 | 4.5e-14 | 244 mm | 24 mm | 2.4 mm | 0.24 mm | 22 mm | 1.6 mm |

**Collisions between neutrals against CX** [own, from EIRENE's rates]: D-D2 is about 1.1e-15 m3/s at 1 eV, 9 times slower than CX. In plasma it matters only where n(D2) is above about 9 n(D+): very cold detached gas and below the dome. D-D was not worked out.

| Machine | Published values | CX Kn on 0.1 m, near target | D2-D2 Kn below dome |
|---|---|---|---|
| ITER | 10-11.6 Pa, partly detached [slides Pitts 2019]; CX path mm in the dense divertor, m in the main chamber (Borodin 2022) [read] | about 0.01 and up | 0.001-0.18, below 0.03 at 10 Pa (Gleason-Gonzalez) [note] |
| EU-DEMO | 40-50 Pa (Subba 2025) [snippet] | plasma values not found | 0.001-0.004 on 0.3 m [own] |
| JA-DEMO | path between neutrals down to 0.01-0.1 m; sub-divertor pressure x2-3 by their collisions (Processes 10 (2022) 872) [read in part] | not worked out | transitional |
| SPARC | peak n 1.3e21-1.3e22; Te at the separatrix 0.9-178 eV (Lore 2024, Table 2) [read]; no pressure found | 0.001-0.02 | not found |
| JET | divertor 1.5 Pa, duct 1 Pa (Henderson 2024) [read] | plasma values not collected | 0.2-4 on the inlet gap [note] |
| AUG | 2.4 Pa SOLPS, 2.6-2.7 measured; n 2-4e20, Te 1-2 eV near the strike point, 15-20 far away (Makarov 2024) [read] | 0.03-0.07 | 0.02-0.07 on 0.3 m [own, 300-1000 K] |
| DIII-D (SAS) | above 1.3 Pa at detachment (EPS 2019) [snippet] | not collected | up to about 0.05-0.15 on 0.3 m [own] |
| C-Mod | 2-4 Pa; path/scale about 0.01 for D2, above 1 for atoms (Stotler 2002) [read] | see left | 0.01 [read] |
| WEST | n 0.8-1e20, Te below 3 eV, detached [snippet]; no pressure found | 0.12-0.17 | not found |
| EAST | no pressure found | - | - |
| JT-60SA | scenario 2: 1.2 and 4.4 Pa at the gates [note]; low density 26 MW: 0.1-0.2, up to 1 Pa (EPS 2025 P5.261) [read] | our runs, density-weighted median: 0.7 (run1) to 0.01 (run10) [measured] | below 0.5 on 45 mm; our runs 2.3-33 [note] |

**Atoms below the dome** [own, from the D/D2 path ratios with EIRENE's rate in the atoms note: 4.2 at 0.5 eV, 13 at 5 eV, 19 at 10 eV]

| Gas below the dome | D2 path | D, 0.5 eV | D, 5 eV | D, 10 eV | So |
|---|---|---|---|---|---|
| JT-60SA, 1.2 Pa, 1119 K | 52 mm | 0.22 m | 0.7 m | 1 m | fast atoms fly freely |
| AUG, 2.5 Pa, 300 K | 7 mm | 28 mm | 87 mm | 130 mm | transitional |
| ITER, 10 Pa, 300 K | 1.7 mm | 7 mm | 22 mm | 32 mm | **collisional, atoms heat the D2** |
| EU-DEMO, 45 Pa, 300 K | 0.4 mm | 1.6 mm | 5 mm | 7 mm | **strongly collisional** |

- Hotter D2 at the same pressure makes the paths longer in proportion. With real cross sections fast atoms get further (ratio 29 instead of 13 at 5 eV).
- So "atoms fly freely below the dome" is a JT-60SA result. It must not be carried over to ITER or DEMO.

## 3. Which atom physics, where
| Process | Plasma | Gap and gates | Below the dome |
|---|---|---|---|
| CX with moving D+ | **needed**, dominant | only with plasma there | leave out (no plasma) |
| Ionisation | needed above about 2 eV | small | leave out |
| Volume recombination | needed when detached: 0.03 to 0.9 % of the flux, run1 to run8, but costly [measured] | no | no |
| D2 break-up as source of D | needed | small | no |
| Reflection, wall table | needed | **dominant** | **dominant**; binding energy: factor 2 below 10 eV [note] |
| Direction kept in reflection | not tested | about 5 % of pumped flux in JT-60SA [note] | the same |
| D on D2 | only if n(D2) above about 9 n(D+) | yes from a few Pa | may be left out in our JT-60SA runs, **not in ITER/DEMO** |
| D heats D2 | through plasma sources | yes | ITER: D2 pressure x2 (Kukushkin 2004) [note] |
| D2 made at the wall | needed everywhere | needed | needed |

## 4. Methods compared
| Method | Regime | Published speed and accuracy | Without changing Eirene? | Judgement |
|---|---|---|---|---|
| View factors + energy groups | no collisions | about 5 % on pumped flux [note]; GTNEUT close to Monte Carlo [read] | yes | right for the sub-divertor up to about 1 Pa |
| **Discrete velocities + one diffusion equation + GMRES** | all, fixed plasma | no published D-atom timing against EIRENE found; sweeps in section 5 | yes, for a fixed plasma | **best fit: we have the DG sweep** |
| GSIS for D atoms (Wen, Zhang, Wu, arXiv 2411.08575) | all | 1.2x (Kn 1) to 18.7x (Kn 0.001), against its own plain iteration only [read] | yes | more than needed for atoms |
| AFN, fluid only | CX Kn below 0.1 **and** CX much faster than ionisation | 5-30 % near the strike point (C-Mod); up to 50 % and more than a factor 2 (JET, high and low recycling) [agent]; more than 10x faster [read] | yes, in B2.5 | as preconditioner or start value; alone only when dense |
| Spatial hybrid, condensation | dense + thin parts | 7-14x (JET), 2.7-26.5x (simplified ITER, no molecules) [read]; 3-6x with molecules, peak values 5-30 % off [agent] | already in our version [agent] | **the bar to beat**; try it before building |
| Micro-macro | all | 5-10x in simple geometry, noise from cancellation [read] | no, in no branch we have [agent] | use its equations, see its own note |
| KDMC | collisional | up to 39x in 1D, slower when many steps are needed (arXiv 2512.23580); reflecting walls still open [read] | no | not for us |
| GBS / KINDNES (characteristics, GMRES; arXiv 2508.11564) | all | 20000 cells: 396 to 34 s against its own older version [note] | other code | shows that a linear GMRES solve works for neutrals |

DEGAS2, NEUT2D (SONIC) and SOLEDGE's use of EIRENE are also Monte Carlo and offer no other atom method. UEDGE uses a fluid model for atoms; I did not look into it further.

**What the GSIS paper did not show** [read]: comparison with Monte Carlo or with GMRES, molecules, real wall tables, or a real divertor shape. Its 2D case is a 250 x 40 slab with 40 x 40 velocities on 40 cores.

## 5. Does CX with a fixed plasma need GSIS?
**Why not [own; the micro-macro agent came to the same reading separately].** After CX the atom has the velocity of a plasma ion. Momentum and energy go to the ions, only the number of atoms is conserved. So the only unknown in the collision term is the density n:

    v . grad f + (nu_cx + nu_ion) f = nu_cx n M(u_i, T_i) + S_recombination + S_break-up
    preconditioner:  div( (nu_cx/nu) u_i n - grad(n T_i)/(m nu) ) + nu_ion n = rest,   nu = nu_cx + nu_ion

This is "diffusion synthetic acceleration", standard in neutron transport. GSIS solves density, flow and temperature because D2-D2 collisions conserve all three; that reason is absent here.

**1D test [measured]** (scratch, slab of 0.1 m, target recycling, wall energies from the table, 32 speeds, 16 directions; balance closes to 1e-6).
Sweeps needed. Plain and "+ diffusion" stop at a true error of 1e-3, GMRES at a residual of 1e-6:

| Case | CX Kn | Plain | Plain + diffusion | GMRES | GMRES + diffusion |
|---|---|---|---|---|---|
| 1.5 eV, 1e19 | 1.3 | 350 | 5 | 14 | 12 |
| 1.5 eV, 1e20 | 0.13 | over 1500 | 5 | 22 | 12 |
| 1.5 eV, 1e21 | 0.013 | over 1500 | 4 | 90 | 13 |
| 1.5 eV, 1e22 | 0.0013 | over 300 (stopped) | 4 | 92 | 14 |
| 3 eV, 1e21 | 0.014 | 110 | 5 | 30 | 10 |
| 10 eV, 1e21 | 0.016 | 13 | 5 | 12 | 9 |
| attached profile with flow | varies | 15 | 12 | 11 | 11 |
| detached profile with flow | varies | 604 | 10 | 21 | 13 |
| dense cold profile with flow | varies | 676 | 8 | 18 | 13 |

- Above about 10 eV nothing special is needed: ionisation ends the history first. The hard case is cold and dense (below 3 eV).
- Diffusion alone, without kinetics: in uniform plasma 1-11 % off in density and at most 5 % in ionisation; in the detached profile 23 % and 43 %. This is my simple diffusion model, not AFN.
- The micro-macro agent's own slab test gives the same picture (7-10 flights with GMRES + diffusion, 8-79 with GMRES alone). There diffusion alone is up to 61 % off in density at 30 eV, against at most 11 % at 10 eV here.
  The setups differ (its wall atoms start at 3 eV, mine mostly as fast reflected atoms); I did not trace the difference. Do not trust diffusion alone in hot plasma, even at small Kn.
- One flight plus one diffusion solve is not enough when detached (ionisation 37 % off; still 12 % after three rounds). Solve to the end with GMRES.
- Limits: 1D, constant CX rate per cell, no D2. In 2D, stretched cells and cells many paths wide can cost more; our D2 solver already showed that.

**Velocity grid** [measured, same test, against 96 speeds and 32 directions]: logarithmic speeds from 0.02 to 2000 eV.
16-24 speeds give ionisation within 0.4 % (attached, detached) and 1.6-3.2 % (dense cold), wall flux within 1.7 %, total number of atoms within 3.2 %. Eight speeds: up to 15 % off in wall energy. Local density where hardly any atoms are left is much worse.
D2 at 300 K needs its own grid: a shared one would waste points on both.

**Cost in 2D.** The present DG sweep takes 13-17 ns per cell, direction and speed on one core [measured, 1487-5566 cells]. For 5000-20000 cells, 96 directions and 24 speeds: 0.2-0.7 s per sweep, so roughly **3-10 s on one core per solve** [own, scaled; the diffusion solve not included].
- Against run1-8 (51000-130000 core-s per step) that is tiny, but those runs bought very low noise. A fair comparison is at equal error and has not been done.
- Against a coupled production step (5.7 CPU-s tracing) it is **no gain in tracing time**. The gain would be a noise-free answer.

## 6. How atoms enter each model
| Model | Unknowns for D | Exchange with D2 |
|---|---|---|
| View factors | arriving D per panel and energy group (about 5), solved from high to low | what is not reflected or pumped leaves as D2 at that panel |
| DG solver | density per cell + arriving flux per panel and speed | break-up of D2 is a source of D; wall gives D2; below an ITER dome also D-D2 collisions both ways |
| Fluid | density (diffusion equation above), or AFN with parallel momentum | the same sources; for ITER/DEMO also a D-D2 energy exchange |

**Coupled chain, in order of effort**
1. *Now:* B2.5 + EIRENE as they are. EIRENE follows D until it converts; our D2 model gets the D2 released at the walls. No atom model needed for this [note].
2. *Fixed plasma, atoms by us:* B2.5 gives n, T, flow and target flux. EIRENE (or later our solver) gives where D2 breaks up. We solve D and return ionisation, momentum and energy sources, and the D2 released per panel.
   This D to D2 to D loop is itself slow at high recycling, so put it inside GMRES too.
3. *Fully our own:* D and D2 solved together, sources straight into B2.5. This needs D2 on D+ elastic collisions and break-up in our solver, and a place in B2.5 to read the sources (not checked).

EIRENE keeps in step 2: molecules, D2+ chemistry, impurities, and the role of reference. In step 3: impurities and reference.
Fluid D2 exists in B2.5 on ITER's branch `feature/fluid_molecules`, unfinished and without D2-D2 collisions [agent]: no model for below the dome.

## 7. Recommendation [own]
| Rank | Step | Early test | Stop if |
|---|---|---|---|
| 1 | Measure D and D2 separately (section 1), plus one `run.log` | run1 and run8, 1 % of the histories | atoms below 30 % of tracing: do molecules first |
| 2 | Try the spatial hybrid / condensation already in SOLPS on one dense case | EIRENE time and peak target values against run8 | it gives 5x within 10 %: then our own solver must offer more (published: 3-6x, 5-30 % off) |
| 3a | Linear D solver in 2D, fixed plasma, diffusion as preconditioner | the 1D slab against EIRENE: same rates, wall, no D2. Density and ionisation within 2 % | more than 5 % off after the wall model is the same |
| 3b | same, on the real divertor mesh, D2 break-up taken from EIRENE | run1 and run8: sweeps at most 30, ionisation per region within 5 % | over 100 sweeps, or slower than EIRENE at equal error |
| 3c | D2 in plasma: elastic with D+, break-up; loop D to D2 to D in GMRES | same two runs, D2 density | - |
| 4 | Below the dome: energy groups for stand-alone use; D + D2 mixture for ITER/DEMO | mono-energetic D on the gates; then a 10 Pa case | groups more than 5-10 % off in pumped flux |

Start value or preconditioner: the scalar diffusion equation first; it is about 15 lines in the scratch test. AFN adds parallel momentum, which the atoms' own equation does not need here. Use AFN only if the diffusion version fails.

**Do not:** build a full GSIS for atoms on a fixed plasma; replace the atoms and expect a faster coupled run with the present settings; use run1-10 as proof for real reflection; carry JT-60SA's free-flying atoms over to ITER or DEMO; start on KDMC or micro-macro inside Eirene.

## Most uncertain
- The D/D2 split is an event model, not a direct measurement.
- 2D sweep counts for atoms are not tested; 1D only.
- Whether noise-free sources allow fewer or longer coupled steps. This decides if any of this speeds up production runs.
- Regime table: no pressure found for SPARC, WEST and EAST, nothing for ARC; DEMO from a search snippet. D-D collisions not worked out.
- Reflection below 10 eV.

## Papers wanted
- Subba, Nucl. Fusion 65 (2025) 086024 (EU-DEMO); Pitts, Nucl. Mater. Energy (2019), 10.1016/j.nme.2019.100696 (ITER; only slides read)
- Van Uytven, Nucl. Fusion 62 (2022) 086023 and Contrib. Plasma Phys. (2022) e202100191; Horsten, Nucl. Mater. Energy 27 (2021)
- Kaveeva, Nucl. Fusion (2018), 10.1088/1741-4326/aae162 (what limits the run time of coupled runs)
- Shafer, Nucl. Mater. Energy 19 (2019) 487; Yang, Nucl. Mater. Energy (2022) (WEST baffle); Rivals, Nucl. Mater. Energy 40 (2024) 101723
- KU Leuven TSVV5 slides, indico.euro-fusion.org events 3178, 3420, 3636 (site timed out)
- Adams & Larsen, Prog. Nucl. Energy 40 (2002) 3: review of diffusion acceleration (named from memory, not looked up)

Read in full or in part: Borodin 2022 (10.1088/1741-4326/ac3fe8), Lore 2024 (Nucl. Fusion 64, 126054), Henderson 2024 (Nucl. Fusion 64, 066006), Makarov 2024 (Contrib. Plasma Phys.), Stotler 2002 (PPPL-3690), arXiv 2411.08575, 2512.23580, 2509.19140.
Scratch: `/tmp/claude-2538070/atoms/` (`events.py`, `cal.py`, `slab.py`, `run1.py`, `run2.py`, `run3.py`, `kn.py`, `cost.py`).
