# GSIS as accelerator (round 1) - WORKING NOTES, unfinished

Read so far (full LaTeX): 1906.05280 (original), 2612.36571 (nonlinear proof), 2409.05895 (GSIS on DTT divertor with absorbing pump!).
- 1906.05280 Table 1 cavity: iterations CIS/GSIS delta 10: 99/31, 100: 1823/36, 1000: -/36. Limiter delta/max(10,delta) needed.
- 2612.36571: proof is 1D periodic, uniform steady state, truncated Fourier modes, small Kn; no walls, no mesh.
- 2409.05895: D2, 3D, pump absorptivity 0.05-0.3, Kn 0.043-4.3, < 100 iterations; flow not compared with DSMC, only the cost.
- 2610.07658 (pressure-based GSIS, Oct 2026): old density-based GSIS needs >= 2818 its in low-Mach gas lock (Sec 4.2); new: 16-20 its, but 10 kinetic sweeps each. Tube table: useful benchmark. Vacuum outlets, mass-flow inlets.
- 2003.09958: Fourier: CIS radius 1-K^2/2, GSIS ~K^2 but ->1 at large K, needs beta=min(K,Kth)/K. AP argument assumes macro eqs solved exactly; Knudsen layer must still be resolved.
- 2311.02605 / 2601.13870: wall boundary flux in macro solver is what limits speed; half-range Maxwellian increments. 2411.08575: plasma-edge neutrals, Table: Kn 1: 1.2x faster, Kn 0.1: 2.7x, Kn 0.001: 18.7x.
