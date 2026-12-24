# D atoms in the view factor model (2026-12-24)
Research only: no project code, no EIRENE run. Marks:
**[code]** read in the EIRENE source or manual; **[table]** computed from EIRENE's TRIM files; **[run]** computed from existing output;
**[read]** source read (the sections named); **[abstract]**, **[snippet]** (search result only); **[own]** own reasoning or estimate, to be checked.

## Answer
**It still holds, with an extra step.** Fast reflection breaks two things: an atom remembers its energy and partly its direction.
- Energy memory is no problem: use a few energy groups, solved one after the other from high to low, ending as D2. If reflection is diffuse this is exact up to panel and group size.
- Direction memory is what is really lost. In the JT-60SA sub-divertor it changes the pumped flux by about 5 % (relative) and moves 5-7 % of the released D2 to other panels [own, section 4].
- **With diffuse walls and the same capture for D and D2, the total number of pumped nuclei does not depend on reflection at all**: it is what the present D2 model gives (section 3).
  So "atoms stick at the first hit and leave as D2" is already right to about 5 % for pumping. It is badly wrong for what returns to the plasma: about half of the atoms go
  back through the gates as fast D, not as cold D2.

## Check first: reflection was switched to a fixed 10 % in run1-run10
- run1 to run10 have `RINTEG = 0.1`, `EINTEG = 0.1` in `eirene.input.json` (REFLECTION_MODELS). In EIRENE this overrides the TRIM table: every atom reflects with chance 0.1 and keeps 10 % of
  its energy, at any energy and angle (`eirmod_reflec.F`, REFLC1; copied to all surfaces in `setup_loc_ref_models.f`) **[code]**.
- The output confirms it: D leaving / D arriving at the sub-divertor walls = 0.092-0.101 in all ten runs; **0.747** in `run_fixed_reflection` (both 0.0, table active) **[run]**.
- All shielded cases also have 0.0. So run1-run10 say little about real atom behaviour. The D shares and energies in the gate-interface note, section 5 (55-80 % at the gates, 6-36 eV),
  come from these runs and will change. In `run_fixed_reflection` D is 34 % of the wall hits with a mean energy of 580 eV: a much hotter plasma; whether it is converged was not checked.

## 1. What can happen to an atom at the wall
| Process | Size | Matters at 300-800 K, steady state? |
|---|---|---|
| Fast reflection as D | table below | **yes, dominant on W and steel above about 2 eV** |
| Release as D2 at wall temperature | the rest | **yes** |
| Slow atom (< 1 eV) bounces without recombining | loss chance per hit on steel 0.39 +- 0.13, W about half of that (Schwarz-Selinger 2014, assumes 600 K atoms) [abstract] | in reality yes; EIRENE converts at once |
| Thermal release as D atoms | sets in above about 1100 K on W (1973 filament study) [snippet]; in equilibrium at 800 K and 1 Pa the D share is of order 1e-9 [own] | no |
| Recombination straight into fast D2 (Eley-Rideal) | the manual names it, chap2b6; not used in these runs | open: size not looked up |
| Uptake by the wall | zero once the wall is saturated; EIRENE: 1 - RECYCT | no, only as pump |

Reflection chance, averaged over cosine incidence **[table]**:
| E [eV] | 1 | 2 | 5 | 10 | 30 | 100 |
|---|---|---|---|---|---|---|
| W, `D_on_W` (used in the runs, binding energy 1.0 eV) | 0.68 | 0.83 | 0.86 | 0.84 | 0.80 | 0.74 |
| W, `D_on_W_5.53` (binding energy 5.53 eV) | 0.03 | 0.15 | 0.45 | 0.64 | 0.72 | 0.72 |
| Fe | 0.19 | 0.53 | 0.78 | 0.79 | 0.73 | 0.63 |
| C | 0.06 | 0.34 | 0.64 | 0.63 | 0.53 | 0.39 |

- **Largest physical uncertainty: the binding energy.** Below 10 eV it changes the result by a factor 2 or more. Eckstein & Biersack 1985: binding reduces reflection below a few eV [abstract].
- Reflected atoms keep on average 81-83 % of their energy on W (5-30 eV, cosine incidence), 71-76 % on Fe, 53-61 % on C, more at grazing incidence **[table]**.
- Molecular dynamics, H on H-covered W, 0.65-2.75 eV (arXiv 2612.26876) [read, main text]: typical loss 0.2-1 eV per bounce. More adsorbed H lowers reflection on W(110) but can double it on W(100).
  The text gives no absolute probabilities, so it does not settle the binding energy.

## 2. What EIRENE does [code] (`eirmod_reflec.F`, `escape.F`, `chap2b6.tex`, `chap1.tex` 1.3)
- **Fast part:** chance p_f = min(RECYCF x table, RECYCT). Table: 12 energies 1-5000 eV, 7 angles; linear in between, extrapolated below 1 eV.
- **Lower limit ERMIN** (0.1 eV in run1-10, 1.0 eV in the shielded and fixed cases): at or below it no fast reflection, the atom becomes D2 at the first hit.
- **Direction:** from the table, together with the energy (AINTEG = 0). Not a cosine law and not a mirror. At 10 eV and 60 degrees incidence the mean cosine of the azimuth is 0.30
  (0 = no memory, 1 = mirror plane), at 80 degrees 0.51; the mean cosine to the normal is 0.55-0.70 against 0.67 for a cosine law **[table]**. EXPPL, EXPEL, EXPIL only work with ILREF = 2, so not here.
- **Thermal part** (molecules only have this one)**:** p_t = RECYCT - p_f, as D2 (ISRT = -1) from a Maxwellian flux at -EWALL (0.07 eV = 812 K), cosine law. The weight is multiplied by 1/2: one D gives half a D2, always.
- **Pump:** the share 1 - RECYCT is absorbed, for D and D2 alike (0.05 in run1-10). It is taken from the thermal part first; only if the table exceeds RECYCT is reflection cut.

## 3. Which assumptions survive
| Assumption | With atoms |
|---|---|
| Straight flight | yes, better than for D2 (section 5) |
| No memory of energy | lost, repaired with energy groups |
| No memory of direction | partly lost; not repairable with view factors alone |

**Energy groups** [own derivation; same structure as GTNEUT below and as non-grey radiosity]. A_i^g = arriving D per panel and group, in nuclei/s; F as in derivation.md; r = share reflected from group h to g <= h:

    A_i^g = sum_j F_ji N_j^g + Y_i^g
    N_i^g = sum_{h >= g} r_i^{h->g} A_i^h                                          (D, highest group first)
    N_i^M = (1 - zeta_i) A_i^M + sum_h (1 - zeta_i - sum_g r_i^{h->g}) A_i^h       (D2, counted in nuclei)

- Atoms only lose energy, so there is one matrix solve per group and no iteration. The view factors are the same for all groups. If r depends on the angle of arrival, it goes inside the view factor integral (still geometry only).
- **Adding all equations removes r**: N = (1 - zeta)(F^T N + Y), the present model. Hence the total pumped flux does not depend on r. Conditions: diffuse, equal capture for D and D2 at every surface, no collisions.
  It holds on every panel, not only in total (reviewer: 4 energy groups, random reflection, equal to 1e-15). Equal capture matters: with pump capture 0.3 for D and 0.15 for D2 a toy case
  drops from 0.55 to 0.43 pumped. run1-run10 and run_fixed_reflection have 0.05 for both, so there it holds; the shielded inputs
  have 0.05 for D and 0.3 for D2 (they carry D2 only, but the closed-loop test made from them has both).
- What the groups add: the split into D and D2 at gates and pump, the energy, and where the D2 is set free.

**Direction.** Published ways:
- GTNEUT (Mandrekas, code manual, w3.pppl.gov) [read: sections 2.4.2, 2.6]: closest existing model. Transmission probabilities between surfaces, isotropic fluxes, walls that send back a fast part R_n with energy R_E/R_n x E
  and a slow part (1 - R_n)(1 - f_abs). Two-group version: fast and slow. It reports very good agreement with Monte Carlo. Molecules are not followed (replaced by slow atoms), and it names direction effects at long
  mean free paths as its weak point. So diffuse fast reflection with groups is an established approximation, not our invention.
- SMARTA (Parodi 2024) [abstract] and Araki 2020 [snippet]: view factors for collisionless gas; SMARTA requires fully diffuse walls.
- Mirror-like walls: extra view factors through mirror images (radiative heat transfer; NASA 1969 report, Cornell 1990) [snippet]. Fits a mirror plus a diffuse part, but TRIM reflection is a broad lobe in between.
- Following position, direction and energy solves it in full. `collisions/dvm.py` already follows directions; at zero collision rate the table could go in there as wall condition [own].
- Molflow+: follows one gas at a time, by Monte Carlo [snippet]. DIVGAS for W7-X (Varoutis 2024) [read in part]: molecules only, wall processes of atoms left out. DIVGAS for JET (Varoutis 2017) has a D/D2 mixture;
  its wall treatment could not be read. For ITERVAC and ProVac3D nothing on atoms was found.

## 4. How many hits, and how large is the error [own estimate, scratch Monte Carlo with the TRIM tables]
Hits until an atom is D2, closed vessel, cosine incidence, ERMIN 1 eV (mean; in brackets the share that converts at the first hit):
| | 3 eV | 5 eV | 10 eV | 30 eV |
|---|---|---|---|---|
| W, binding 1.0 | 3.6 (16 %) | 4.6 (14 %) | 5.4 (16 %) | 5.2 (20 %) |
| W, binding 5.53 | 1.3 (75 %) | 1.6 (55 %) | 2.2 (36 %) | 3.0 (28 %) |
| Fe | 1.9 (39 %) | 2.7 (22 %) | 3.4 (21 %) | 3.7 (27 %) |
| C | 1.5 (56 %) | 1.9 (36 %) | 2.2 (37 %) | 2.1 (48 %) |

JT-60SA sub-divertor, 10 eV atoms entering through both gates with a cosine law, gates open, pump capture 0.3 (in brackets 0.05). Shares of incoming atoms, noise about 0.002-0.003:
| Wall model | back as D | set free as D2 inside | D2 set free on the wrong panels | pumped, D + D2 |
|---|---|---|---|---|
| TRIM table as in EIRENE | 0.51 (0.53) | 0.35 (0.44) | - | **0.241 (0.063)** |
| diffuse, chance and energy from the table | 0.54 (0.55) | 0.34 (0.43) | 5 % | 0.226 (0.060) |
| diffuse, fixed chance 0.8 | 0.50 (0.51) | 0.38 (0.47) | 7 % | 0.228 (0.059) |
| mirror, chance from the table | 0.49 (0.51) | 0.35 (0.46) | 6 % | 0.262 (0.068) |
| all stick at the first hit | 0.00 (0.00) | 0.95 (0.99) | 37-41 % | 0.228 (0.059) |
| fixed 0.1, as in run1-10 | 0.05 (0.05) | 0.90 (0.94) | 35-38 % | 0.228 (0.059) |
| TRIM with binding 5.53 | 0.33 (0.33) | 0.60 (0.66) | 15 % | 0.232 (0.061) |

- 5 eV gives the same picture; at 30 eV the D/D2 split does too. If all atoms enter in one steep direction: 61-67 % go back as D, and a mirror puts 23-34 % of the D2 on the wrong panels (diffuse: 6-7 %). So diffuse is the better simple choice.
- Check on the estimate: all diffuse rows (0, 0.1, 0.8, table) give the same pumped total, as section 3 demands.

## 5. Collisions
D on cold D2, compared with D2-D2 at 300 K. Real: momentum transfer cross section of D + D2, IAEA APID vol. 8 (Krstic & Schultz 1998), table 5.5 [read: this table]. EIRENE: AMMONX, k = exp(-20.669) T^0.25 for D-D2 and
exp(-20.945) T^0.25 for D2-D2 [cm3/s] [code]; taken as constant below 0.1 eV for D-D2 too, as found earlier for D2-D2 [own].
| D energy | 0.5 eV | 1 eV | 3 eV | 5 eV | 10 eV |
|---|---|---|---|---|---|
| mean free path D / D2, real | 2.7 | 4.3 | 16 | 29 | 63 |
| the same, EIRENE's rate | 4.2 | 5.9 | 10 | 13 | 19 |

- The view factor model is off by 1.1 % at Kn 10 (own D2 results, coupling note). An atom of 5-10 eV has that Kn when D2 is at **Kn about 0.5-0.8** (EIRENE's rate) or 0.15-0.35 (real cross section). [own]
- So where the D2 needs the collision model, fast atoms can still fly straight. Below 1 eV this no longer holds.
- EIRENE's cross collision replaces the whole velocity by one from a Maxwellian; a real glancing collision does much less. It therefore stops fast atoms too early. D-D: not worked out, fewer partners as long as D2 dominates.
- The other direction may matter: atoms carry eV, so they can heat the D2. The coll cases have the cross terms switched off [code].

## 6. If EIRENE follows the atoms
- EIRENE follows D until it converts, leaves or is pumped, and hands over only the D2 set free at the walls. Reflection, energy and direction are then right by construction, atoms need only a few hits, and the table for D2 stays exact.
- **For the coupling an atom model adds nothing.** It is needed only without EIRENE: a stand-alone model, fast scans of geometry or pump, or an estimate of the D/D2 split at a pressure gauge or pump.
- Needed for it: D with RECYCF = 1, RINTEG = EINTEG = 0, and gates that let D out again. With absorbing gates about half of the atoms would be missing on the plasma side.

## 7. Recommendation [own]
1. **Now, for coupling:** EIRENE follows D, first-hit table for D2. No atom model.
2. **Stand-alone, first try:** the three equations above with diffuse reflection and about 5 groups (e.g. > 30, 10-30, 3-10, 1-3 eV, below 1 eV = D2 at the next hit).
   - Data: `D_on_W`, averaged over cosine incidence, and the energy spectrum of D at the gates (EIRENE block 10). Cheap: same view factors, one extra solve per group.
   - One group with a fixed chance 0.8 is a useful first check: it already gives the split within 0.04.
3. **Checks against EIRENE** (collisions off, mono-energetic D of 5, 10, 30 eV on the gates, RINTEG 0, ERMIN 1, same capture): D leaving per gate and pump, D2 set free per surface, pumped total.
   First set AINTEG tiny but above 0 (e.g. 1e-6) with EWALL > 0: EIRENE then reflects diffusely with the energy from the table **[code, untested]** and must agree within noise. Then AINTEG = 0: the difference is the direction effect alone.
4. **It is not enough if:** the pumped total is off by more than about 5-10 %, the D2 release on the walls near the pump is off by more than about 10 %, or the inflow is strongly directed.
   Next step then: directions in `dvm.py` with the TRIM table as wall condition.

## Papers wanted
- Low-energy reflection: Eckstein & Biersack, Appl. Phys. A 38 (1985) 123, 10.1007/BF00620463; Thomas, Janev, Smith, IAEA INDC(NDS)-249 (1991); Eckstein, IPP 9/132 (2002)
- Recombination on W and steel: Rutigliano, Santoro, Balat-Pichelin, Surf. Sci. (2014), 10.1016/j.susc.2014.05.007 (700-1350 K); Schwarz-Selinger, Jacob, Kersten, J. Appl. Phys. 116 (2014),
  10.1063/1.4886123; Melin & Madix, Trans. Faraday Soc. 67 (1971)
- D/D2 in a sub-divertor: Varoutis et al., Fusion Eng. Des. 121 (2017) 13, 10.1016/j.fusengdes.2017.05.108
- Methods: Araki, J. Comput. Phys. 406 (2020) 109146; Parodi et al., SMARTA (2024), 10.1063/5.0187438; Stacey & Mandrekas, Nucl. Fusion 34 (1994) 1385
