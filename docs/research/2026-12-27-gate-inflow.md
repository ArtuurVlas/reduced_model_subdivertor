# The gas through the gates with its measured place and direction (2026-12-27)
Until now our solver let the D2 that comes down through the gates enter evenly along the gate and spread around straight down (cosine). For the plasma of run10 that costs 3-4 % at the gates (2026-12-26-run10-pump-and-loop.md).
**Reviewed 27 Dec** (findings_gate_inflow.md): code and numbers right; corrected below: "pumped +2 % stays open" was overstated, the errors of case A were too small, and what each test proves was not said. Not checked: gate_trace.c, the variants with only place or only direction, first hits, timing, arriving with collisions against an independent code.
**What the tests prove.** In tests 1 and 2 the inflow and the D2 made at the walls come from the same EIRENE run that is compared with, so part of the noise cancels. The closed loop is compared with other runs of EIRENE, so that is the fair test. But EIRENE gives the inflow and the wall sources in every round: this tests our transport below the gates and the hand-over, it is not a prediction without EIRENE.
Marks: **[M]** measured in EIRENE's output, **[S]** read in the source, **[E]** estimated.

## Design
**What EIRENE can give with input files only [S]:**
| Way | Gives | Missing |
|---|---|---|
| surface counts (fort.44) on strips along the gate, first hits per piece of wall | place, landing place | direction only by working back; hot and cold together |
| energy spectrum per surface (used until now) | energy | place, direction |
| angle spectrum, ISPCOPT 1; Legendre series of the angle per energy bin, ISPCOPT 2 (update_spectrum.F) | angle with the normal, per energy | which side it leans to: only the cosine is kept |
| momentum per triangle (fort.46) | mean direction near the gate | up and down mixed, no spread |
| **printed trajectories** (TRCHST, I1TRC, I2TRC; ISYPLT < 0 drops kinds of events; plot_dummy/eirmod_plt2d.f) | **every crossing: place, direction in 3D, energy, weight** | nothing; much output |

**Choice: the trajectories.** They give the joint distribution, so hot and cold gas each keep their own angle, and nothing has to be worked back or fitted. EIRENE prints some 2 kB per collision with a surface; a small filter (reference_checks/gate_trace.c) reads that from a pipe and keeps only the crossings of the gates (100 bytes each). gate_trace.sh runs a case that way: 200 000 particles per source, one core, about 10 minutes.
gate_flow.py turns EIRENE's weights into molecules per second with EIRENE's own count per source.

**In the solver:** dvm.solve(..., arriving={gate: {"place", "velocity", "strength"}}), one entry per molecule that comes in.
- Each molecule goes to the panel it crosses, and there to the 3 nearest directions and 3 nearest speeds of the grid, with weights that are exact for 1, cos, sin of the angle and for 1, c, c^2 of the speed. So flux, momentum (both directions) and energy of the input are kept to rounding. No smoothing, no fit, no number to choose.
- The price: weights can be slightly negative, and the inflow has the noise of the sample. Both average out in the fields; the noise of the shares is checked below by halving the sample.
- Without the argument nothing changes: old and new code give the same results bit for bit (4 cases with and without collisions). Change in dvm.py: one new function, a few lines elsewhere.
- (Later the same day it works with collisions="real" too: 2026-12-27-real-inflow.md.) Not for collisions="real" yet (refused with an error): collisions/groups.py splits the inflow by temperature and would have to split the molecules by energy.

**Test order:** free flight on EIRENE's own input, then with D2-D2 collisions, then the closed loop. Pumped share: +2 % was open before this work and may stay open.

## Results
Case B = plasma of run10 (45 % of the D2 comes down the gates), case A = test plasma (8 %). All in % of EIRENE's value: pumped / up gate 1 / up gate 2.
**How the gas comes in [M], case B:** it skims. Gate 2: 70 % between -30 and +15 degrees from horizontal, 30 % in the left tenth of the gate. Gate 1: 35-45 % along the gate to the upper left, 20 % in the right tenth. Hot and cold gas (above and below 0.3 eV) come in at nearly the same angles.
Check of the filter: count and energy of the printed crossings equal fort.44 for every source and both gates (5 and 4 digits).

**1. Free flight on EIRENE's own input [M]**
| | EIRENE | even, straight down | measured |
|---|---|---|---|
| B | 0.0440 / 0.4646 / 0.4915 | -1.8 / -3.8 / +3.8 | **+2.1 / +0.5 / -0.7** |
| A | 0.0701 / 0.5286 / 0.4018 | -0.1 / -0.3 / +0.3 | -0.3 / -0.3 / +0.4 |
- Place and direction belong together (B): only the place measured -9.8 / -6.7 / +7.2, only the direction -3.6 / -3.2 / +3.4. The link between energy and angle does not matter for the shares.
- The panels at the ends of the gates must be small (3 mm; 15 mm gives +1.2 / -1.5 at the gates), because skimming gas passes the corners there. More directions: < 0.1 %. Half the molecules: 0.1-0.2 %.
- The same without any mesh (straight lines to the first hit, then view factors): B +2.3 / +0.2 / -0.4, A +0.9 / +0.3 / -0.5. So the solver is not the cause of what is left.
- Pumped +2.1 % in B is against one pass of EIRENE (0.0440). Against the longer 0.0445+-0.0004 it is about +1 %, EIRENE's own noise.

**2. With D2-D2 collisions, EIRENE's own input [M]** (4 passes of 100 000 particles, the first left out)
| | EIRENE | even, straight down | measured |
|---|---|---|---|
| B | 0.0512+-0.0005 / 0.5012+-0.0012 / 0.4471+-0.0014 | -2.8 / -3.0 / +3.8 | **+0.1 / +0.4 / -0.4** |
| A | 0.0672+-0.0011 / 0.5424+-0.0024 / 0.3889+-0.0012 | +0.4 / +0.6 / -0.5 | +0.2 / +0.6 / -0.5 |
- B: what is left is within EIRENE's noise, and halving the sample moves it 0.1-0.3 %. Against the longer, independent runs of 12-26 (0.0506 / 0.5032 / 0.4462): +1.2 / 0.0 / -0.2 %; that is the fairer number.
- Density below the gates in B: +3 % (before -3 %; EIRENE's scatter between runs is about 1-2 %).

**3. Closed loop, against EIRENE alone [M]** (gate_loop.sh; EIRENE alone from 12-26: B 0.0506 / 0.5032 / 0.4462, A 0.0676 / 0.5455 / 0.3863)
| | loop with the old inflow (12-26) | loop with the measured inflow | same loop, only the solver's last step with the old inflow |
|---|---|---|---|
| B, rounds 2-5 | -1.9 / -4.3 / +5.1 | **+1.4 / +0.6 / -0.8** | -1.2 / -3.1 / +3.6 |
| A, rounds 2-3 | +0.5 / -0.2 / +0.3 | -0.1 / +0.2 / -0.1 | +0.4 / -0.1 / +0.2 |
- Errors [E]: gates in B about 0.4 %, pumped in B about 1 % (runs of EIRENE alone give 0.0504-0.0514), A about 0.5 % (two rounds; another run of EIRENE alone differs by 0.6-0.7 % from the reference). A can not tell the two inflows apart: the old one is within 0.5 % too. The rounds are **not independent repeats**: each starts from the one before, and with the plasma of run10 REPEAT does not change the random numbers of the plasma sources. So the scatter of the rounds (0.0-0.2 % in B) is too small as an error bar. Round 1 (+0.6 / -1.1 / +1.1 in B) was not settled (what our solver returns still changed by 4-6 %, later at most 2 %) and is left out, in A too. With it: B +1.2 / +0.3 / -0.4, A -0.3 / +0.1 / +0.1.
- Left in B: gates within 2 errors. Pumped +1.4 % against three runs of EIRENE alone, +1.0 % when two more runs are pooled with them: about the size of the error, so **an excess is not shown**. Something to look at if longer runs confirm it (free flight): more D2 hits the walls next to the pump than in EIRENE (+5 to +9 %, A and B), elsewhere much less (B +1 %, A +2 to +4 %); part of that may be how our panels are matched to EIRENE's surfaces. Not followed up.

## In a normal run
- Input files only: TRCHST, I1TRC, I2TRC, ISYPLT and the pipe for unit 6 (gate_trace.sh does it). EIRENE's CPU time +23 % (63 against 51 s, one short run each); 85 MB per 4 passes; the solver 5-11 s instead of 4-11 s.
- **Not done:** collisions="real" (real D2). The D2 that goes up is still handed to EIRENE evenly along the gate, cosine. Both cases are the straight slice with plate 74 away.
