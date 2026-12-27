# The gas through the gates with its measured place and direction (2026-12-27)
Until now our solver let the D2 that comes down through the gates enter evenly along the gate and spread around straight down (cosine). For the plasma of run10 that costs 3-4 % at the gates (2026-12-26-run10-pump-and-loop.md).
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

**Choice: the trajectories.** They give the joint distribution, so hot and cold gas each keep their own angle, and nothing has to be worked back or fitted. EIRENE prints some 2 kB per collision with a surface; a small filter
(reference_checks/gate_trace.c) reads that from a pipe and keeps only the crossings of the gates (100 bytes each). gate_trace.sh runs a case that way: 200 000 particles per source, one core, about 10 minutes.
gate_flow.py turns EIRENE's weights into molecules per second with EIRENE's own count per source.

**In the solver:** dvm.solve(..., arriving={gate: {"place", "velocity", "strength"}}), one entry per molecule that comes in.
- Each molecule goes to the panel it crosses, and there to the 3 nearest directions and 3 nearest speeds of the grid, with weights that are exact for 1, cos, sin of the angle and for 1, c, c^2 of the speed.
  So flux, momentum (both directions) and energy of the input are kept to rounding. No smoothing, no fit, no number to choose.
- The price: weights can be slightly negative, and the inflow has the noise of the sample. Both average out in the fields; the noise of the shares is checked below by halving the sample.
- Without the argument nothing changes: old and new code give the same results bit for bit (4 cases with and without collisions). Change in dvm.py: one new function, a few lines elsewhere.
- Not for collisions="real" yet: collisions/groups.py splits the inflow by temperature and would have to split the molecules by energy.

**Test order:** free flight on EIRENE's own input, then with D2-D2 collisions, then the closed loop. Pumped share: +2 % was open before this work and may stay open.
