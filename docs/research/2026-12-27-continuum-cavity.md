# The continuum end: lid-driven cavity against Navier-Stokes (2026-12-27)
**The kinetic solver reaches the Navier-Stokes solution.** Re 100, slip taken out: rms error 0.97, 0.23, 0.049, 0.015 % of the lid speed on 12, 24, 48, 96 cells per side (second order). No setting was tuned.

![profiles and convergence](2026-12-27-continuum-cavity.png)

**Reference:** Marchi, Suero & Araki 2009 (1024 x 1024 cells, stated error below 4e-6), u on the vertical and v on the horizontal centre line, 15 points each. More accurate than Ghia 1982 (129 x 129: its largest return flow at Re 100 is 1.5 % too small).
**How a gas gets there:** Re = 2 delta U / v0. At a fixed Re a slower lid means a denser gas, so slip (Kn = 0.886 / delta) and compression (Mach^2) both vanish with U. "Slip taken out": straight line through two lid speeds to U = 0.

rms error in % of the lid speed, BGK, 24 directions, as run (with slip):

| Re | U / v0 | Kn | 24 cells | 48 cells | 96 cells |
|---|---|---|---|---|---|
| 10 | 0.1 | 0.018 | 1.92 | 1.95 | |
| 10 | 0.01 | 0.0018 | 0.25 | 0.22 | |
| 100 | 0.1 | 0.0018 | 0.29 | 0.32 | 0.34 |
| 100 | 0.05 | 0.0009 | 0.22 | 0.16 | 0.17 |
| 100 | 0.025 | 0.0004 | | 0.09 | |
| 400 | 0.1 | 0.0004 | 0.64 | 0.14 | |
| 400 | 0.05 | 0.0002 | 0.72 | 0.16 | |
| 1000 | 0.1 | 0.0002 | 1.10 | 0.32 | |

- Slip taken out on 48 cells: Re 10 0.024 % (from U = 0.01 and 0.02; 0.13 % from 0.05 and 0.1), Re 100 0.05 %, Re 400 0.23 % (there the mesh error is the larger part and the straight line does not help).
- Shakhov and ES-BGK give the same within 0.01 % (Re 100, 48 cells; ES-BGK); without hot gas the standard model is ES-BGK. 48 directions instead of 24: 0.0002 %.
- **Limit:** Kn 0.00009 (Re 1000 at U = 0.05; reviewer: also Re 100 and 400) finds no solution ("Newton step fails"), on 12, 24 and 48 cells. An error message, no wrong answer; much denser than a sub-divertor.
- **Not tested here:** density and temperature (the reference is incompressible).

In the overview: `benchmarks.py --only continuum` (Re 100 and 400). Test: `test_dense_gas_becomes_navier_stokes`. Script `reference_checks/published2/continuum_cavity.py`, figure `figure_continuum.py`. **Reviewed 27 Dec** (findings_v1.md): table, viscosity, convergence and repeats right. A viscosity wrong by 1 % would show only with slip taken out (0.05 -> 0.09 % on 48 cells), and the test on 24 cells does not see 3 %.
