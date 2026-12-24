# Monte Carlo as a fast model, and is BGK good enough? (round 1)

STATUS: INTERIM NOTES, being written (2026-12-24). Not yet the final report.

- DIG (GSIS + DSMC), Luo & Wu 2024, arXiv 2407.06818: Table 2 cavity. Kn 0.1: DIG 0.38 core-h against DSMC 0.32 (no gain).
  Kn 0.01: transition 0.24 against 17 core-h, steady sampling 18 against 80. Cells may be larger than the mean free path, time step not.
- LVDSMC for BGK, Hadjiconstantinou 2009, arXiv 0905.2218: relative noise independent of signal size (Fig. 3), gain when dT/T < about 0.1.
- PICLas VRBGK 2026, arXiv 2606.25813: open code, variance-reduced BGK/Shakhov/ES-BGK.
- Shakhov/ES against DSMC (He, plates), Ambrus 2020, arXiv 1909.11552: direct effects within 8 % at delta 1, cross effects 10-35 %.
- Boltzmann tables (hard sphere, Maxwell) for channel, square duct, tube: Wu 2017, arXiv 1612.04488.
- BGK orifice against DSMC: Pantazis & Valougeorgis 2011, Table 2: +1 % (delta 0.1), +8 % (delta 1), +7 % (delta 10).
- EIRENE BGK error against DSMC "presently not quantified": Moscheni 2026, arXiv 2606.29800, appendix on numerical evidence.
- KEY: Gleason-Gonzalez, KIT dissertation 2022 (publikationen.bibliothek.kit.edu/1000152187): DSMC of the JT-60SA sub-divertor itself, D2,
  VHS, 45 mm gap, section 5.1.3. Scenario 2: Kn < 0.5, inflow 1118-1336 K at 314-589 m/s, walls 293 K, pump 3 %.
  Collisions raise the pressure 20-40 % against collisionless (Fig. 5.26), temperature differs 3-46 %. No BGK/EIRENE run in it.
- KEY: Sharipov & Seleznev 1998 (NIST open PDF), Tables 1, 6, 7, 11, 16, 18, 26: BGK fine for isothermal flow (about 2 %), bad for thermal creep/heat.
- KEY: Kotov Juel-4257, solps-iter/doc/Kotov_SOLPS42_Report.pdf, ch. 2 and app. A.3: EIRENE BGK rates, tests only relaxation + Couette;
  "strictly valid only for isothermal flow". Kotov p. 33 says conductivity overestimated by 50 %, Kukushkin IAEA 2004 says underestimated: check sign.
