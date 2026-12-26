# D atoms below the gates: design (2026-12-26)
Marks: **[read]** number or equation read in the source; **[file]** read back from output or data files; **[snippet]** search result only; **[own]** own estimate.

## 1. Why the molecules are good enough to go on
"Good enough" here means: the D2 model is no longer the largest known gap. In run10 EIRENE gives +31 % pump hits by neutral collisions, of which D2 with D2 is only about 12 %. Leaving out D costs far more than what is still wrong in D2.

| Test of D2 alone | Error |
|---|---|
| Published channel flow, thermal creep, heat between plates (ES-BGK), slit into vacuum | 0-0.4 %, 0.3-1.0 %, 1.0-1.5 %, about 1 % |
| Own particle simulation, real cross sections, 11 cases, two shapes (temperature groups): pumped / density | mean 1.1 / 0.9 %, largest 2.1 / 2.0 % |
| The same, five cases not used while building it: pumped | -1.0 to +0.5 % |
| EIRENE, 8 shielded cases (its own rate): pumped | mean 0.6 %, largest 1.8 % |

**Not covered, also not by this step:** rotation and vibration of D2 (heat conduction); forward scattering at high energy (all scattering is even in all directions); the cross section between 1 and 100 eV (25 % to a factor 2);
walls of very different temperature together with hot gas; EIRENE below Kn 0.5; the pump balance of run10 (another note). Collisions inside the cold gas are a relaxation, so at Kn about 1 an error of about 1 % stays (why-not-exact).

## 2. Collision model for D with D2
| Candidate | Verdict |
|---|---|
| **One Maxwellian per pair, Bobylev et al. 2018** (equations 9-16 of arXiv 2505.19735 [read]) | **taken**. Momentum and energy exchange are those of the Boltzmann equation, for any mass ratio. Already used for hot D2 (`hot.py`) |
| Pair rates of EIRENE (Holway form in `modbgk.f`) | the same equations with rate = momentum exchange rate [read]. So one code does both, only the rates differ |
| Andries, Aoki, Perthame 2002 | one target per species. Right when the two gases are identical, but a fast D then heats all D2 around it at once: the known fault with hot gas. Paper itself not read |
| McCormack 1973 | only for small deviations; a table to compare with (section 6) |
| Temperature groups for D and D2 | probably best for dense gas with hot D, but the combination is not published: ask the user first |

    D is taken out n_D2 k times per second and comes back with  u = (m_D u_D + m_D2 u_D2) / (m_D + m_D2),
    T = T_D + b (T_D2 - T_D) + c |u_D - u_D2|^2,   b = 2 m_D m_D2 / (m_D + m_D2)^2 = 4/9,   c k_B = m_D m_D2^2 / (3 (m_D + m_D2)^2);   D2 the same with the roles swapped.
**Changed after the first tests.** With a Maxwellian there (as EIRENE does) shear stress and heat flux came out up to 25 % and 39 % too low in the test of section 6.3, because each collision
wipes out all memory. Bobylev's rate is free ("to be fit according to the Boltzmann interaction rates"); choosing it by the viscosity repairs the stress but gives too few collisions
(pumped share 2-3 % low). So "real" keeps the rate and puts D back with the part of the shear stress and heat flux that the Boltzmann equation leaves it: the coefficients nu(3)-nu(6) of
McCormack 1973, as printed in Ho et al. 2016, equation A.2 [read]. This is the ellipsoidal idea of Holway (stress) and of Shakhov (heat) per pair of gases. For a rate that does not depend on
speed it is exact [own derivation, tested against drawn collisions]. The parts are published, this combination is ours; nothing is fitted. Unlike Bobylev's form it has no proof of positivity or of the H-theorem [added after review]. "eirene" keeps the Maxwellian.
D with D: ES-BGK with the right viscosity ("real"), BGK ("eirene"). D2 with D2: as now, one gas.

## 3. Rates
**"eirene"** (AMMONX, `xstel.f`, `modbgk.f`): k = exp(b0) T^0.25 cm3/s, b0 = -21.322 (D-D), -20.669 (D-D2), -20.945 (D2-D2), T never below 0.1 eV.
- D-D2 takes the temperature (m_D2 T_D + m_D T_D2) / (m_D + m_D2).
- **With the reaction cards that SOLPS writes by default (`uinprprc.F:99-104`) the rate is not the same both ways** [corrected after review: a matter of the cards, not of the BGK scheme]. The isotope factor is 1 for D on D2 and
  1/4 for D2 on D. In run10 [file, `atoms_eirene_rates.py`; counts per file in the results note] D on D2 collides 1.414 times as often per pair as D2 on D above 0.4 eV; below 0.1 eV equal. Up to 29 % of the energy D loses disappears.
- "eirene" does it as EIRENE; `symmetric=0.5`: factor 1/2 both ways, as cards with swapped masses would give; `symmetric=True`: factor 1 both ways, the upper end. Both conserve.

**"real"**: mean of g Q(g) over two Maxwellians, Q the momentum transfer cross section, scattering taken as even in all directions.
| Pair | Source | Range | Check and uncertainty |
|---|---|---|---|
| D-D2 | Phelps, J. Phys. Chem. Ref. Data 19 (1990) 653, Table 8, H on H2 [read; agrees with his Table 9 within 0.3 %] | 0.067-67 eV centre of mass | tied to measured diffusion near 0.1 eV and to data from 500 eV; **interpolated in between** |
| D-D2, colder | 17.5e-20 m2 x (3.75 km/s / g)^0.9 for H-H2, Panarese & Longo, arXiv 1109.4763 [read], from the ab initio values of Stallcop 1996 | below 0.067 eV | joins Phelps within 1 % |
| D-D2, second opinion | Krstic & Schultz, IAEA APID 8 (1998), Table 5.5 [read] | 0.1-100 eV | 1.65 x Phelps at 0.1 eV, equal at 1 eV, 1/4 at 10 eV |
| D-D | viscosity cross section, the same volume, Table 4.2 [read] | 0.1-100 eV; below: last slope | gives the viscosity of H at 4400-11150 K 3-11 % below the measured values quoted in arXiv 1304.4010 (Table 2) [read] |
- D for H: same forces, so the same cross section at the same centre of mass energy (the IAEA volume shows this, eq. 139).
- Diffusion of H in H2 at 293 K, 1 atm: Phelps 2.16, Panarese 2.20, IAEA 1.39 cm2/s; measured 1.8 +- 0.13 (Sancier & Wise) [snippet]. **So D-D2 is known within about 20-25 % at room temperature and a factor 2-4 at 10 eV.**
- Phelps is the default because the D2-D2 table comes from the same paper and it follows measurements; the IAEA table is kept as the other end, to see how much it matters.

## 4. Walls
Rules of EIRENE (`eirmod_reflec.F` [read]), for every surface with capture z (pump, partly open gate; 0 for a wall):
- reflected as D with chance p = min(table(E, angle), 1 - z); captured: z; the rest, 1 - z - p, is set free as **half a D2** at the wall temperature, cosine law.
- `reflection=(0.1, 0.1)`: the fixed 10 % of run1-run10, keeping 10 % of the energy. `reflection="D_on_W"` (any TRIM file): chance and energy spectrum from the table, against energy and angle of arrival. `None`: all stick.
- At or below ERMIN (0.1 eV in run1-run10) nothing is reflected.
- **Direction after reflection: cosine law.** EIRENE takes it from the table. The earlier note puts this at about 5 % of the pumped flux; the particle simulation will show both.
- Largest physical uncertainty: the binding energy in the tables (factor 2 or more below 10 eV, note on atoms in view factors).

## 5. Solver (`collisions/atoms.py`, `atomsweep.c`; `dvm.py` unchanged)
- D needs its own velocities: 300 K to 1000 eV, and a wall rule that depends on energy. So full 3D velocities (direction in the plane x speed x angle to the plane) with the same linear DG sweep on the same mesh.
  Reflection puts energy between two speeds on both, so that particles and energy are exact.
- D for given D2: Newton-GMRES as in `dvm.py`. D2 for given D: `dvm.solve` with `partner=` (exchange) and `released=` (D2 made at the walls). In turn until the fractions settle.
- Through the gates: D as Maxwellians per gate, as for D2. Nothing else makes D below the gates: no plasma there.
- Without D the call goes straight to the existing model, so nothing can change.

- **Plates in the gas** (added for run10): a line in the mesh, each piece two panels, one per side. A share `through` of what arrives flies on with the same velocity, inside the sweep; the rest meets the wall rules of
  section 4. The same order as in EIRENE (`escape.F:476-484` [read]: first the draw for transparency, then the wall).

## 6. Checks, in this order
1. No collisions: D nuclei in = out. With cosine walls and equal capture the pumped nuclei do not depend on reflection at all and must equal the view factor model (earlier note, section 3). Fields and D/D2 split against particles.
2. Collisions: conservation; relaxation of a uniform mixture against theory and particles; two halves of one gas = one gas (stress and heat between plates).
3. **Published:** Ho et al., Int. J. Heat Mass Transfer 96 (2016) 29, open access [read]: Ne-Ar between plates, hard spheres, Boltzmann equation, shear stress, heat flux, speed, density and temperature per species. Mass ratio 1.98, so nearly D-D2.
4. A room with gates against our particle simulation, extended to two gases.

## Papers to get (paywall or not found)
Bobylev et al., Kinet. Relat. Models 11 (2018) 1377; Andries, Aoki, Perthame, J. Stat. Phys. 106 (2002) 993; Stallcop, Partridge, Levin, Chem. Phys. Lett. 254 (1996) 25 (H-H2, ab initio);
Lynch & Michael (diffusion of H in H2, the measurement behind Phelps); erratum of Phelps, J. Phys. Chem. Ref. Data 20 (1991) 1339.
