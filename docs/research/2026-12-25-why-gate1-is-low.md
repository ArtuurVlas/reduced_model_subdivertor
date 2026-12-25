# Why gate 1 comes out low in the coupled loop (2026-12-25, agent; being reviewed)
Question of the user. Share of the D2 below the gates that goes up through gate 1, EIRENE + our model minus EIRENE alone: -0.4 % at 7e19 and 5e18 /m3, -0.6 % at 3.9e19.
Scripts and results: /scratch/leuven/380/vsc38070/claude_keep/gate1/. No jobs, Eirene module untouched, nothing changed in collisions/ or the coupling scripts.

**Answer.** It is the hand-over, not the collision model. We let the D2 that comes down through the gates enter evenly along the gate and spread around straight down (cosine). In EIRENE it skims across the gates.
Of the D2 coming down that starts from the plasma side, 38 % first lands on the dome next to gate 2 (we assume 10 %) and 12 % on the dome next to gate 1 (we assume 4 %). Gas that skims past gate 1 goes back up through it more often.

## Is the shift real?
Yes. With exactly the same gas going in, our solver against EIRENE alone gives -0.18 +- 0.04 (5e18), -0.32 +- 0.07 (3.9e19) and -0.26 +- 0.03 % (7e19): below zero in all nine pairs, and hardly dependent on density.
At 3.9e19 another -0.28 +- 0.06 % comes from the loop itself: slightly less D2 is made at the inner wall and the pump, and 5-7 % more comes down. Why was not traced.

## What each assumption does, without collisions below the gates
Extra EIRENE runs with every wall cut in 2-4 pieces and counting strips under the gates (6e5 particles per source; 3 runs at 5e18, 2 at 3.9e19, 1 at 7e19). Change of our shares in %, pumped / gate 1 / gate 2, when that assumption is replaced by EIRENE's count:
| Cause | 5e18 | 3.9e19 | 7e19 | |
|---|---|---|---|---|
| total error of our hand-over | +0.40 / **-0.38** / +0.04 | +0.58 / **-0.22** / -0.28 | +0.73 / **-0.28** / -0.34 | measured |
| D2 coming down: direction | +0.17 / **+0.33** / -0.47 | +0.08 / **+0.15** / -0.22 | +0.03 / **+0.19** / -0.22 | measured |
| D2 coming down: place along the gate | -0.29 / -0.03 / +0.27 | -0.45 / +0.07 / +0.31 | -0.49 / +0.04 / +0.38 | measured |
| D2 made at the walls: place within a surface | -0.16 / +0.05 / +0.09 | -0.16 / +0.05 / +0.09 | -0.15 / +0.06 / +0.07 | measured |
| left over | +0.11 / -0.03 / -0.06 | +0.06 / +0.05 / -0.10 | +0.12 / 0.00 / -0.11 | within the noise |

Error of the totals 0.04-0.12 (5e18, 3.9e19); one run at 7e19, so no error bar there.

## With collisions, on the input of EIRENE alone
| Gate 1, our solver minus EIRENE alone | 5e18 | 3.9e19 | 7e19 |
|---|---|---|---|
| as it is now | -0.18 | -0.32 | -0.26 |
| place and direction as counted, cold gas only (below 2000 K) | +0.10 | +0.04 | +0.21 |
| the same for all gas | +0.28 | +0.32 | +0.58 |

The deficit goes away. How far it goes over to the other side depends on the hot molecules: EIRENE counted molecules, not energy, so the direction of the few hot ones is not known. The directions were worked out from where the gas lands first, in steps of 15 degrees.
**Not solved:** at 7e19 the pumped share then becomes 1.0-1.4 % too low and gate 2 about 0.7 % too high. So part of the good agreement of the pumped share there (0.0 +- 0.3 %) is two errors that cancel. At 5e18 (-0.1 to -0.3 +- 0.2) and 3.9e19 (-0.2 to -0.5 +- 0.1) this is small.

## Ruled out (change of gate 1)
- Geometry and matching of panels to EIRENE's surfaces: exact view factors give the same as our solver within 0.02 %; exact overlap instead of the nearest surface 0.01 %.
- Directions 48 to 96: 0.01 %; speeds 28 to 40: 0.00 %; mesh 15 to 10 mm: +0.15 % for the panels as they fall on the surfaces, 0.00 % with exact overlap (free flight).
- Counting: the formulas for EIRENE alone and for the loop give the same D2 made (0.03 %); molecules are balanced within 0.06 %.
- Collision model: the shift is there without collisions.

## What could be done (not built)
1. Let EIRENE count along the gate and on finer pieces of the walls (input file only; pieces must start at nodes of the triangle mesh and keep their ILPLG, else EIRENE does not find them).
2. Let `dvm.incoming` take the gas coming down with its place and direction instead of a cosine.
3. To know the direction of the hot molecules: a count per energy on the pieces of wall. Without this step 2 only moves the error.
