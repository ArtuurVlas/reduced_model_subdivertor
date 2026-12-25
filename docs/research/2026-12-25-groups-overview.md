# How the numbers of groups influence speed and accuracy (2026-12-25)

**The temperature groups matter most.** With hot gas in the inflow, treating everything as one gas takes 2-4 s but is 2-8 % wrong. Groups a factor 2 apart in temperature take 5-43 s and bring the pumped fraction within 2 % of the particle simulation.
**The numbers of directions and speeds hardly matter:** at most 0.2 % in the answer.
**I would take:** a factor 2 between the groups, 24 directions, and the number of speeds that the code picks itself. Take a factor 1.41 (2-5 times slower) in two cases: all inflow around 1000 K, or a wide mix of temperatures in dense gas (Kn 0.3). With only 300 K gas no groups are needed.

![Error against computing time](2026-12-25-groups-overview.png)

All runs: D2 in the JT-60SA sub-divertor, 15 mm mesh, one core, same collision cross section as the particle simulation.
"Wide mix": the flux is shared equally by gas of 300, 1000, 3000 and 10 000 K. "12 % hot": 12 % of the flux at 20 000 K, the rest at 300 K.

## A. Temperature groups
Pumped fraction, its error against the particle simulation, and computing time:

| Inflow | Particle simulation | One gas | Groups a factor 4 apart | Factor 2 | Factor 1.41 |
|---|---|---|---|---|---|
| Wide mix, Kn 10 | none | 0.2377, 2 s | 0.2324, 5 s | 0.2329, 5 s | 0.2330, 10 s |
| Wide mix, Kn 1 | 0.2721 | 0.2928 (+7.6 %), 3 s | 0.2645 (-2.8 %), 10 s | 0.2695 (-1.0 %), 14 s | 0.2704 (-0.6 %), 53 s |
| Wide mix, Kn 0.3 | 0.3360 | 0.3585 (+6.7 %), 3 s | 0.3231 (-3.8 %), 21 s | 0.3300 (-1.8 %), 43 s | 0.3319 (-1.2 %), 183 s |
| 12 % hot, Kn 1 | 0.2440 | 0.2548 (+4.4 %), 3 s | 0.2437 (-0.1 %), 10 s | 0.2455 (+0.6 %), 17 s | 0.2457 (+0.7 %), 44 s |
| 12 % hot, Kn 0.3 | 0.2710 | 0.2867 (+5.8 %), 4 s | 0.2639 (-2.6 %), 15 s | 0.2697 (-0.5 %), 29 s | 0.2707 (-0.1 %), 135 s |
| All inflow 1000-1500 K, drifting | 0.4687 | 0.4801 (+2.4 %), 3 s | 0.4745 (+1.2 %), 11 s | 0.4696 (+0.2 %), 15 s | 0.4677 (-0.2 %), 35 s |
| All inflow 1100 K, Kn 0.5 | 0.3139 | 0.3245 (+3.4 %), 2 s | 0.3235 (+3.1 %), 12 s | 0.3197 (+1.9 %), 15 s | 0.3148 (+0.3 %), 35 s |
| Only 300 K, Kn 1 | 0.2421 | 0.2451 (+1.3 %), 2 s | not needed | not needed | not needed |

The part of the error that comes from the groups: difference with a factor 1.41 (largest of the three fractions / density, rms). Last column: density error against the simulation that is left with a factor 1.41.

| Inflow | One gas | Factor 4 | Factor 2 | Density error left |
|---|---|---|---|---|
| Wide mix, Kn 10 | 2.0 / 1.1 % | 0.3 / 0.2 % | 0.04 / 0.04 % | no simulation |
| Wide mix, Kn 1 | 8.3 / 5.8 % | 2.2 / 2.8 % | 0.3 / 0.7 % | 1.3 % |
| Wide mix, Kn 0.3 | 8.0 / 7.1 % | 2.6 / 4.5 % | 0.6 / 1.5 % | 2.3 % |
| 12 % hot, Kn 1 | 3.7 / 5.7 % | 0.8 / 1.4 % | 0.1 / 0.3 % | 0.5 % |
| 12 % hot, Kn 0.3 | 6.0 / 7.5 % | 2.5 / 4.7 % | 0.4 / 1.1 % | 1.2 % |
| All inflow 1000-1500 K | 3.4 / 2.9 % | 1.6 / 1.7 % | 0.4 / 0.7 % | 1.0 % |
| All inflow 1100 K | 3.1 / 3.2 % | 2.8 / 2.9 % | 1.6 / 1.7 % | not saved |

- **Group error or model error?** Still narrower groups (a factor 1.26, four cases) change the fractions by at most 0.1 %, and by 0.3 % at 1100 K. So what is left at 1.41 is mostly the collision model itself: -1.2 to +0.7 % in the pumped fraction with hot gas, +1.3 % in cold gas. Finer groups cannot remove that.
- **A factor 4 can be right by luck.** With 12 % hot at Kn 1 its pumped fraction is nearly exact, but its density is worse than with a factor 2 (1.2 against 0.4 %). At Kn 0.3 its density is 6-7 % off, about as bad as one gas.
- Thin gas (Kn 10) needs fewer groups: a factor 4 is enough there.

## B. Directions and speeds
Groups a factor 2 apart. Change: largest of the three fractions / density, against the finest (48 directions, or 20 speeds).

| Setting | Wide mix, Kn 1: time | Change | All inflow 1000-1500 K: time | Change |
|---|---|---|---|---|
| 12 directions | 11 s | 0.09 / 0.11 % | 11 s | 0.17 / 0.15 % |
| **24 directions** | 14 s | 0.04 / 0.03 % | 15 s | 0.04 / 0.03 % |
| 48 directions | 21 s | finest | 23 s | finest |
| 8 speeds | 12 s | 0.003 / 0.005 % | 13 s | 0.005 / 0.010 % |
| 12 speeds | 13 s | at most 0.001 % | 15 s | at most 0.001 % |
| 20 speeds | 17 s | finest | 20 s | finest |
| **speeds picked by the code** | 14 s | 0.001 / 0.006 % | 15 s | 0.001 / 0.004 % |

Going to 12 directions saves about a quarter of the time. That is fine for a quick look.

## C. Letting the code choose the groups
Three rough trial runs estimate the group error. The code then takes the widest groups with an estimate below 2 %.

| Inflow | Factor chosen | Estimated group error | Found (against 1.41) | Total time | Time with a fixed factor 2 |
|---|---|---|---|---|---|
| Wide mix, Kn 10 | 4 | 0.4 % | 0.3 % | 8 s | 5 s |
| Wide mix, Kn 1 | 2 | 0.9 % | 0.7 % | 27 s | 14 s |
| Wide mix, Kn 0.3 | 1.41 | 1.4 % | not known | 225 s | 43 s |
| 12 % hot, Kn 1 | 4 | 1.5 % | 1.4 % | 24 s | 17 s |
| 12 % hot, Kn 0.3 | 2 | 1.7 % | 1.1 % | 59 s | 29 s |
| All inflow 1000-1500 K | 2 | 1.6 % | 0.7 % | 24 s | 15 s |
| All inflow 1100 K | 1.41, with a warning | 2.3 % | 0.3 % (against 1.26) | 45 s | 15 s |
| Only 300 K | none | 0 | - | 2 s | - |

The estimate was never too low where it could be checked. For a single run a fixed factor 2 is faster, even where the code picks 4. The choice pays off when many similar runs follow (coupling to the plasma code), because it is made once, and in the two cases that need 1.41.

## What is uncertain
- Times are good to about 20 %: the machine was shared.
- One geometry only. A long narrow duct, or gas much thinner than Kn 10, may need more directions.
- The particle simulation has an error of its own, a few tenths of a percent from its cells (0.4677 with 10 mm cells, 0.4687 with 5 mm, all inflow hot). Differences below about 0.3 % with it mean nothing.
- With the viscosity of real D2 instead of that of the simulation, the pumped fraction rises by 0.1-0.6 % with groups. The picture stays the same.
- At 1100 K the error does not fall regularly when the groups get narrower, so any estimate there is weak. An earlier test found that a factor 1.41 does not always settle with warm inflow (850 K at Kn 1). The code then takes a factor 2 and says so.
- Denser gas than Kn 0.3 was not measured here.

Every number above was measured again today, except the results of the particle simulations. Those are from the earlier notes and their saved output.
