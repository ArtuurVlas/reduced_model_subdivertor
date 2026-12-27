# Our collision models against published solutions, not against EIRENE (2026-12-26)

Reviewed 2026-12-26: the comparisons were confirmed, the conclusion about EIRENE's rate was too wide and is corrected below ("Corrections after the review"). Second round, with other groups: `2026-12-26-published-references-2.md`. Data, scripts and all results: `docs/research/reference_checks/published/` (`references.toml` = every source, table or figure, definitions and stated accuracy; `summary.py` prints every number below).

## Answer
1. **The kind of reference you asked for exists: density, velocity and temperature everywhere, as numbers, in the transitional regime.** Three cases: a cavity with a moving lid (Kn 9 to 0.09), a channel between two reservoirs with gas flowing in and
   out (Kn 10), and a backward-facing step (Kn 0.01). All three are from one group (E. Roohi, 2026) and none is peer reviewed yet: treat them as good, not as certain. A fourth, peer-reviewed case (two boxes joined by a channel, Kn 0.2) has the profiles on the centre line.
2. **"Exact" is rare.** These are very accurate numerical solutions of the Boltzmann equation (0.05-0.3 %) or particle simulations (DSMC), like the tabulated cavity of your CFD course. Truly exact is only the case without collisions.
3. **Our solver is right.** It converges to the exact value without collisions (0.02 %), and with the same collision model as the authors it gives their numbers within 0.6 % in 11 of 12 conditions of the channel between reservoirs (the other: 1.3 %). Two more same-model checks are less sharp: the step (Shakhov, +1.6 % in flow) and their BGK cavity (0.2-0.4 % of the lid speed).
   So the differences in the fields, and in flow driven by temperature, come from the collision model. For some flow numbers the reference is not sharp enough to say so: see the step and the cavity at delta 10.
4. **With the right viscosity all three models do well in the cavity:** velocities within 0.03-0.2 % of the lid speed. Pressure-driven flow: BGK and Shakhov 1-4 % too high, ES-BGK up to 9 %. Flow driven by temperature differences separates them most:
   Shakhov is best, ES-BGK second, plain BGK clearly worst.
5. **EIRENE's collision rate is wrong for gas near 300 K, and right near 800 K.** Near 300 K it gives D2 a viscosity 1.38 times too low (9.2 against 12.6 uPa s). In a long channel at 300 K that makes the flow 16 % too high at delta 5 and 23 % at delta 10; below delta 2 the BGK form is the larger part of a 3 % error.
   **For the production runs (walls 812 K, gas 900-1060 K) the rate is within 1-7 %, and what is left is the BGK form.** In the sub-divertor itself the rate changes the pumping by at most 2.6 % (300 K, Kn 0.3).

delta = size x pressure / (viscosity x sqrt(2kT/m)), about 0.89 / Kn: below 0.1 nearly no collisions, above 50 nearly a fluid.

## The references, and how exact they are
Class A: exact. B: accurate solution of the same simplified collision model (tests our solver). C: Boltzmann equation or DSMC (tests the physics).

| Case | Class | What is published | Stated accuracy | Regime |
|---|---|---|---|---|
| Channel without collisions | A | share that gets through; we solved the exact integral equation, Sazhin's figure agrees within 0.6 % | exact | Kn infinite |
| Moving-lid cavity, doi 10.5281/zenodo.25310432 | C | **all fields** | 0.05 % of the lid speed | delta 0.1, 1, 10; lid up to Mach 1.1 |
| Same cavity with BGK (same group, web page) | B | all fields | not stated, not converged | delta 0.1, 1, 10 |
| Channel between two reservoirs, Boltzmann-SI web page | C, and B for Shakhov | **all fields** (Kn 10), flow (Kn 1-20) | flow 0.2-0.3 %; the Boltzmann field itself is about 1 % slow | Kn 1-20 |
| Backward-facing step, Boltzmann-SI web page | C, and B for Shakhov | **all fields** | DSMC 0.14 % (flow), but Boltzmann is 1.9 % lower, unexplained | Kn 0.01 |
| Box-channel-box, 600 / 300 K, Jaiswal et al., Phys. Fluids 31 (2019) 082002 | C | centre line of density, temperature, speed | not stated; its two methods differ a few % in speed | Kn 0.2 |
| Long channel, Wu et al., J. Comput. Phys. 338 (2017) 431 | C | flow, table | 0.5 % | delta 0.01-100 |
| Long channel, BGK (Cercignani & Pagani, in Sharipov & Seleznev 1998) | B | flow, table | 4 digits | delta 0.1-10 |
| Slit into vacuum, Sazhin, JETP 107 (2008) 162 | C | flow, figure | 0.2 % + 0.2 % reading | delta 0.02-200 |
| Channels into vacuum, Sazhin 2009 | C | flow, figure | 0.2 % + 0.2-0.4 % reading | delta 0.02-1000 |

The figures of Sazhin and Jaiswal were read from the drawing commands inside the PDF, not by eye.

## Results 1: whole fields
**Moving-lid cavity**, five cases, against the Boltzmann equation. rms difference over the domain in % (velocity: of the lid speed; density and temperature: of their largest change). Finest mesh, 48 x 48.

| Case | Model | velocity along / across | density | temperature | flow of the vortex |
|---|---|---|---|---|---|
| delta 0.1 | BGK / Shakhov / ES-BGK | 0.03 / 0.02, all three | 0.2 / 0.2 / 0.2 | 0.5 / 0.3 / 0.2 | +0.2 / +0.2 / +0.3 |
| delta 1 | BGK / Shakhov / ES-BGK | 0.11 / 0.12 / 0.14 along | 0.5 / 0.7 / 0.8 | 2.5 / 1.2 / 1.7 | +1.3 / +1.3 / +1.8 |
| delta 10 | BGK / Shakhov / ES-BGK | 0.13 / 0.15 / 0.21 along | 1.4 / 1.8 / 2.1 | 1.5 / 1.8 / 2.0 | +1.1 to +1.5 / +1.3 to +1.7 / +2.0 to +2.4 |
| delta 1, lid Mach 0.55 | BGK / Shakhov / ES-BGK | 0.12 / 0.12 / 0.15 along | 0.5 / 0.6 / 0.6 | 1.7 / 0.8 / 1.2 | +1.3 / +1.4 / +1.9 |
| delta 1, lid Mach 1.1 | BGK / Shakhov / ES-BGK | 0.15 / 0.14 / 0.17 along | 0.7 / 0.5 / 0.5 | 1.4 / 0.6 / 0.9 | +1.6 / +1.6 / +2.3 |
| delta 10 | **EIRENE's rate** | 0.77 | 5.8 | 4.2 | +7.3 |

Largest local differences: 0.2-1.0 % of the lid speed (next to the lid), density up to 6 %, temperature up to 7 % of its largest change. The vortex numbers of EIRENE's rate at delta 0.1 / 1: +0.4 / +3.4 %.
Your textbook-style check works: at delta 0.1 the difference from the table drops from 0.16 to 0.04 to 0.03 % when our mesh goes 12, 24, 48. At delta 1 and 10 it stops at the values above: that is the collision model.

**Channel between two reservoirs** (gap h, length 5h, wall temperature linear along it). At Kn 10, T2/T1 1.21, p2/p1 0.88, inside the channel against DSMC, rms, all three models: density 0.07-0.08 %, temperature 0.06 %,
speed 1.6 (Shakhov), 1.8 (ES-BGK), 2.2 % (BGK) of its mean; the speed includes the noise of the DSMC. This is a weak test of collisions: leaving them out changes the flow by only 4.5 %. The flow in thicker gas says more:

| T2/T1, p2/p1, Kn | DSMC / Boltzmann | BGK | Shakhov | ES-BGK |
|---|---|---|---|---|
| 1.21, 0.88, 10 | 0.01904 / 0.01912 | -1.5 / -1.9 % | +0.1 / -0.4 % | +0.7 / +0.3 % |
| 1.21, 0.88, 5 | 0.01846 / 0.01844 | -2.3 / -2.2 % | +0.2 / +0.4 % | +1.1 / +1.3 % |
| 1.96, 1.12, 1 (small net flow: creep against pressure) | 0.00899 / 0.00901 | -37 / -37 % | -8 / -8 % | -16 / -16 % |
| 0.16, 0.32, 1 | 0.0582 / 0.0576 | +14 / +15 % | +4 / +6 % | +12 / +13 % |

Class B check: Shakhov against their Shakhov, 12 conditions with diffuse walls (18 more on the page have mirror-like channel walls, which our solver does not have: not run) (Kn 1-20): 11 within 0.6 %, one +1.3 % (there their own value is a 2.4 % extrapolation). That is against their solver on a grid; their particle solution scatters more (up to 1.6 % from ours). They do not state the viscosity law of those runs.

**Step, Kn 0.01, pressure ratio 2.** Differences in % (fields: rms over the rms of the field, temperature as T minus wall). Mesh 40 cells over the height.

| Model | flow against DSMC / Boltzmann | speed along, against DSMC | density | temperature |
|---|---|---|---|---|
| BGK | +1.2 / +3.2 | 1.1 | 1.0 | **43** |
| Shakhov | +0.2 / +2.2 | 0.8 | 0.5 | 4.5 (noise of the DSMC itself 4.6) |
| ES-BGK | +0.3 / +2.2 | 1.0 | 0.5 | 5.1 |
| BGK with EIRENE's rate (20 cells) | +18 / +21 | 24 | 3.9 | 102 |

**The flow cannot rank the models:** DSMC and Boltzmann differ by 1.9 %, the three models by 1 %. The temperature can: BGK's 43 % is about 1.1 % of the wall temperature (3 K at 300 K), ten times the error of the other two. As a same-model check: our Shakhov flow is 1.6 % above theirs.
Our Shakhov solution is nearer to the DSMC (+0.2 %) than theirs (-1.4 %). Not explained: they say their inlet and outlet conditions differ from those of the DSMC; we used the ones of the DSMC. We had to assume that Kn uses the VHS free path.

**Box-channel-box, 600 to 300 K at equal pressure, Kn 0.2** (thermal creep). Centre line against the Boltzmann equation, rms (mean) in %, finest mesh; speed relative to its peak of 10.7 m/s:

| | none | BGK | BGK, EIRENE's rate | Shakhov | ES-BGK | temperature groups |
|---|---|---|---|---|---|---|
| speed | 90 (+87) | 18 (-16) | 24 (-21) | **1.7 (-1.5)** | 6.9 (-6.0) | 8.0 (-6.1) |
| density | 3.9 | 0.4 | 0.7 | 0.06 | 0.1 | 0.2 |
| temperature | 2.5 | 0.2 | 0.3 | 0.07 | 0.08 | 0.1 |

The groups are not converged in this case (peak speed 10.1, 9.1, 9.4 m/s on three meshes, uncertainty 7 %); on average they behave like the ES-BGK model they contain. DSMC lies 1-3 % from the Boltzmann line, and gives the same order: Shakhov 3.0, ES-BGK 4.4, BGK 15 %.

## Results 2: flow rates
**Long channel, small pressure difference.** Difference from the Boltzmann equation of hard spheres in %:

| delta | 0.5 | 1 | 2 | 5 | 10 | 50 |
|---|---|---|---|---|---|---|
| BGK | +2.6 | +2.5 | +2.3 | +2.1 | +1.5 | -0.1 |
| Shakhov | +3.5 | +3.5 | +3.4 | +2.9 | +1.9 | - |
| ES-BGK | +8.7 | +7.8 | +6.2 | +4.2 | +2.6 | 0.0 |
| **BGK with EIRENE's rate** | +0.2 | +3.0 | +7.6 | +16 | +23 | +33 |

Class B: our BGK against the published BGK +0.1 to +0.3 % on this mesh, -0.3 to +0.2 % on the finer one. **Trap:** the hard-sphere column of Wu et al. uses a viscosity 1.6 % too low (seen from its own slope at large delta, our conclusion); corrected here.

**Slit into vacuum.** Same distance to the outer boundary as in the paper (it matters: 3 % between 5 and 50 slit widths, in theirs and ours alike).
delta 0.1: BGK +0.2 %. delta 1: BGK +1.4 to +1.6 % at every distance (5, 10, 20, 30, 50), ES-BGK +2.9 to +3.2 % (5, 10, 20). delta 10: BGK +0.4 %. With EIRENE's rate +4.4 % (delta 1) and +1.9 % (delta 10).
**Channel as long as high:** exact 0.6844 without collisions, ours 0.6845. delta 1: BGK +1.9, ES-BGK +3.4 %. delta 10: BGK +4.4, ES-BGK +4.6 % (EIRENE's rate +9 %).

**Not used: channel ten times as long as high.** All our models are 4-10 % above Sazhin (BGK +3.6 % at delta 1, +8 % at delta 10), although without collisions we have the exact value (0.2405, exact 0.2406).
The flow of Wu's long channel, without any solver of ours, also points to higher values than Sazhin (`long_into_vacuum.py`). Either that curve is low or its definition differs in a way we did not find. The mismatch grows with length at delta 10 (slit +0.4, l/h 1 +4.4, l/h 10 +8 %) but not at delta 1: the +4.4 % just above is doubtful too, and nothing here rests on it.

## Is our own error small enough?
![Convergence](2026-12-26-published-references-convergence.png)

Mesh, directions and speeds were refined separately. Black line: distance from the exact value; the others: from our own limit (cavities and step: from the finest mesh).

| Case | Meshes | Order seen | Left on the finest mesh | Directions | Speeds |
|---|---|---|---|---|---|
| Channel without collisions, l/h 10 | 2, 4, 8, 16 cells | 1.9 | 0.02 % from exact | 0.06 % (96 to 192) | - |
| Channel between reservoirs | 4, 8, 16, 32 | 1.9 | 0.01 % | 0.02 % | < 0.01 % |
| Cavity, vortex flow | 12, 24, 48 (96) | 2 (delta 0.1, 10), none clear at delta 1 | 0.02 % | 0.03 % | < 0.01 % |
| Step | 10, 20, 40 | none: 0.1965, 0.1966, 0.1961 | 0.25 % | 0.01 % | < 0.01 % |
| Box-channel-box, peak speed | 4, 8, 16 | 4 | 0.04 % | 0.01 % (24: 0.15 %) | < 0.01 % |
| Slit, delta 1 / 10 | 2, 4, 8 | - / 2.7 | 0.01 / 0.03 % | 0.01 % | 0.01 % |
| Long channel, BGK | 4, 8, 16 | 1.8 | 0.1 % | 0.15 % (delta 0.5), 0.07 % (delta 1) | not tested |

The table is for flows averaged over the volume, which settle unusually fast. The gas that really passes the openings, which is what pumping means, needs a finer mesh. Numbers of the reviewer; the long channel repeated here with the same outcome:

| Flow through the openings | coarse | middle | fine | limit |
|---|---|---|---|---|
| Long channel, delta 1, BGK, 4 / 8 / 16 cells | +12 % | +3.3 % | +0.8 % | 1.537 (published 1.539) |
| Between reservoirs, T ratio 1.96, 4 / 8 / 16 cells | +2.5 % | +0.6 % | +0.1 % | 0.0083 |
| the same, volume average | -1.2 % | -0.4 % | -0.1 % | 0.0083 |

Both ways go to the same limit, so no conclusion changes.

So the mesh limits in most cases; directions matter as much in the long channel and between the reservoirs, speeds never. Not refined: Shakhov and ES-BGK in the long channel, slit cases at delta 0.1, most channels into vacuum, EIRENE's rate (one mesh or two). Their mesh error is that of the refined neighbours, about 0.1-0.5 %.
The published BGK cavity is not a sharp test: its hard-sphere sister with the same code and mesh has 4 % too little return flow, and that is what we see against its BGK (velocity 0.2-0.4 % rms, twice the difference from the good Boltzmann solution).

## What this means for EIRENE as a reference
- Agreement with EIRENE shows that we solve the same equation, no more. How far that equation is from real D2 depends on the temperature of the gas. EIRENE's rate over that of real D2 (from the measured viscosity; above 2200 K extrapolated):

| T [K] | 200 | 300 | 400 | 600 | 812 | 1000 | 1500 | 2000 | 3000 |
|---|---|---|---|---|---|---|---|---|---|
| ratio | 1.56 | **1.38** | 1.26 | 1.11 | **1.01** | 0.95 | 0.84 | 0.77 | 0.73 |

- The "factor 1.37" runs in this report therefore stand for gas near 300 K only, not for the production runs with walls at 812 K.
- In a long channel at 300 K: at delta 1 +3.0 %, of which BGK +2.5 and the rate 0.5; at delta 2 +7.6 (rate 5); at delta 5 +16 (rate 14); at delta 10 +23 (rate 22).
- **In the sub-divertor itself the effect is much smaller** (audit of 2026-12-24, same solver): EIRENE's rate gives +2.6 % pumping at Kn 0.3 and +1.2 % at Kn 0.05 with walls of 300 K, and -0.6 % at 812 K (Kn 1), where Shakhov instead of BGK changes +2.8 %.
- What BGK gets wrong at any rate is heat: temperature in the step, and a flow driven by temperature alone 16 % too slow (box-channel-box). These references are for atoms; D2 also carries heat in its rotation, so the size of this error does not carry over to D2.
- "EIRENE's rate" here is BGK with a constant rate, 1.37 times the collisions that the gas should have. It was run in our solver, not in EIRENE. The published gases are hard spheres or VHS, not D2.
- In the case with T2/T1 0.16 this variant is 40 % off, but its cold side is 48 K, where neither the constant rate nor a hard sphere describes D2. Do not use that number.
- No model wins everywhere. Pressure-driven flow: BGK is nearest, ES-BGK worst. Flow and heat driven by temperature: Shakhov is nearest, BGK worst. Shakhov has the smallest worst case but finds no solution next to a vacuum.

## Weak points found in our solver (nothing was changed)
0. **For you to know: Shakhov, the best model for cold gas, has no solution next to a vacuum, and `dvm.solve` does not say in its result whether it converged** (only a warning). A "converged" entry would be a small change; not made.
1. **Next to a vacuum many cases find no solution:** Shakhov in a slit or short channel (delta 1 and 10); ES-BGK in the slit with a large outer room (30 widths, delta 0.1, 1 and 10); BGK at delta 100. For the others the vacuum side was stepped down in density and extrapolated (checked: 0.05 %).
2. One ES-BGK run (slit, delta 1, room 30) came back with a flow of 1.85 instead of about 1.19. It did warn ("not converged", balance 0.5 % off), so it is no silent error, but a script that ignores warnings would use it.
3. The solver knows no moving walls. The lid was made of absorbing gates that send back what they receive, with the lid's velocity (`lid_cavity.py`): exact, and no change to `collisions/`.
4. My own error, corrected: the groups always use the cross section of real D2 for hot molecules, so the density of a test case must be chosen for real D2. The first run did not do that and looked worse (speed -11 instead of -6 %).

## Searched, and what is missing
- Searched: arXiv, OpenAlex, Zenodo, figshare, web pages of codes with validation cases. Peer-reviewed full fields **as numbers** in a flow with inlet and outlet at Kn 0.1-10: none found. Papers mostly print contour plots, too weak for a comparison.
- **Worth an e-mail:** Jaiswal, Hu, Alexeenko (2D fields of the box-channel-box case; peer reviewed, Boltzmann and DSMC).
- **Round pipes and orifices** have good tables too (orifice: Ho & Graur 2014; not read in detail). They need an axisymmetric solver: an extra term that turns the velocity direction along the flight and weights with the radius. That is a new sweep, not a setting. Not started.
- Constructed (manufactured) solutions are the other route to exact fields; that is the other agent's report.

### Papers wanted (publisher refused automated download or needs a subscription)
| Paper | What for |
|---|---|
| Tantos, Litovoli, Teichmann, Sarris, Day, Fluids 9 (2024) 78, doi 10.3390/fluids9030078 (free in a browser) | **first choice:** Tables 1, 3, 6: planar straight and widening channels, DSMC and Shakhov, several pressure ratios; settles the l/h 10 question |
| Rovenskaya, Polikarpov, Graur, Computers & Fluids 80 (2013) 71, doi 10.1016/j.compfluid.2012.05.007 | slit, Boltzmann equation and S-model |
| Graur, Polikarpov, Sharipov, ZAMP 63 (2012) 503, doi 10.1007/s00033-011-0178-4 | slit, BGK and S-model, several pressure ratios |
| Sazhin, Vacuum 115 (2015) 75, doi 10.1016/j.vacuum.2015.02.016 | slit and channel "benchmark" |
| Vargas, Tatsios, Valougeorgis, Stefanov, Phys. Fluids 26 (2014) 057101, doi 10.1063/1.4875235 | closed box with walls of different temperature, DSMC and Shakhov |
| Varoutis, Day, Sharipov, Vacuum 86 (2012) 1952 (number not checked) | finite channels, pressure ratios |
| Berman & Maegley, Phys. Fluids 15 (1972) 772 (number not checked) | printed values of the exact case |

## Corrections after the review (2026-12-26)
1. **Wrong: "EIRENE's collisions are a poor reference in denser gas ... 3 %, rising to 30 %".** It had no temperature with it. True near 300 K and in a long channel; not at 812 K and not for the sub-divertor. Rewritten in answer 5 and "What this means for EIRENE".
2. Cavity, delta 10: vortex flow +1.1 to +1.5 % for BGK, not +1.4 %. The reference has 0.4 % net flow through the middle, where there must be none.
3. "The differences come from the collision model" now limited to fields and temperature-driven flow; the step's flow is uncertain by 2 %.
4. Same-model checks: the step and the BGK cavity are now named, and the 18 conditions with mirror-like walls that were not run.
5. Mesh error of the flow through openings added. The result files and the convergence figure were missing from git; added.
6. Left out without a word in the first version: the peer-reviewed cavity of Ghiroldi & Gibelli (J. Comput. Phys. 2014). It is in the second report.

## What was run
Everything above on cores 15 and 16, 0.5 s to 4 minutes per run. Four fast cases are now tests in `tests/test_benchmarks.py`: exact channel, fields between two reservoirs, cavity fields, thermal creep between boxes.
