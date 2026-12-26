# run10: where the 2 % against 5 % comes from, and the coupled loop with the walls and pump of run10 (2026-12-26)
Local processes on 3 cores, no jobs, solps-iter only read. Marks: **[M]** measured in EIRENE's output, **[S]** read in the source or input, **[E]** estimated, **[A]** assumed.

## 1. The pump does take 5 %. Two things were left out of the count
**At the pump:** D atoms that hit it leave as D2. So "D2 arriving minus D2 leaving" is what is pumped minus what is made there. **Below the gates:** D also turns into D2 on surface 74, a half
transparent plate across the space (from 222.4, -264.3 to 244.9, -288.6 cm), which was missing from our list of walls. That is the 4 %.

Frozen copies of run10 (real_case_inputs.py), run10_balance.py. Pumped = EIRENE's own table "PUMPED FLUX", not 5 % x hits. 1e21 particles/s, +- from the iterations **[M]**:
| Pump alone (surface 103) | no neutral collisions | only D2-D2 | all collisions |
|---|---|---|---|
| D2 arriving | 69.07 | 82.31 | 90.38 |
| D2 made there from D: (D arriving - D leaving - D pumped) / 2 | 2.03 | 1.99 | 1.75 |
| D2 leaving | 67.65 | 80.18 | 87.61 |
| D2 pumped, from EIRENE's table | 3.45 | 4.12 | 4.52 |
| **pumped / arriving** | **5.000 %** | **5.000 %** | **5.000 %** |
| arriving - leaving, as counted before | 2.06 % | 2.58 % | 3.06 % |
| not accounted for | 0.00001 % | 0.00001 % | 0.00001 % |

D pumped: 5.07 / 4.99 / 4.99 (+- 0.05) % of the D that arrives.

| Space below the gates | no neutral collisions | only D2-D2 | all collisions |
|---|---|---|---|
| **D** down through the gates | 97.28 | 96.33 | 91.22 |
| D up | 5.61 | 5.66 | 7.34 |
| D turned into D2 at walls / plate 74 / pump | 80.68 / 6.68 / 4.07 | 79.13 / 7.33 / 3.98 | 73.58 / 6.60 / 3.50 |
| D pumped | 0.24 | 0.23 | 0.21 |
| not accounted for | < 1e-9 | < 1e-9 | < 1e-9 |
| **D2** down through the gates | 35.85 | 40.56 | 42.00 |
| D2 made at walls + plate 74 + pump | 45.71 | 45.22 | 41.84 |
| D2 up | 78.01 | 81.71 | 79.32 |
| D2 pumped | 3.45 | 4.12 | 4.52 |
| not accounted for, share of D2 in | +0.11 +- 0.06 % | -0.06 +- 0.05 % | -0.01 +- 0.04 % |
| the same without plate 74, as before | -4.0 % | -4.3 % | -3.9 % |

**All ten production runs** (run10_pump_production.py, original fort.44, with 5 % for D and D2 **[S]**): arriving - leaving runs from 1.2 to 2.5 %, but with the D2 made there added it is 4.98-5.00 % in every run.

What else was checked:
- **Input [S]:** RECYCT 0.95 for D and D2 on 103; RECYCF 0 for D2, 1 for D (only lets D reflect fast, 10 % does). EIRENE takes weight x (1 - RECYCT) out at every hit.
- **From behind** the pump plate is not seen (ILSIDE 3): no count, no pumping. The walls behind it recycle all, so nothing is lost there.
- **Units:** wldna, wldnm, wldra, wldrm count particles, a D2 as one. PUMPED FLUX is in ampere of particles; only its total counts a D2 twice.
- **No sink or source in the volume:** D closes to 1e-9, so no D2 is split below the gates. No other surface there pumps.
- The D2 balance scatters by about 0.02 % of the wall hits, with both signs and also without collisions (19 runs). Not traced; it averages out.

**So:** 0.05 x hits is the pumped D2, and all numbers with it stand. The earlier tests of the loop are not touched: plate 74 is fully transparent there and the D2 made at the pump was counted.
real_case_compare.py now counts plate 74. real_case_model.py is not usable: our geometry has no plate.
