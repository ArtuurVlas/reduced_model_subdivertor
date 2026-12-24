# Exchanging gas with EIRENE through input files only (2026-12-24)

Read-only study: manual, source, existing output. No EIRENE run was made for it.
Marks: **[C]** certain (read in source/manual or checked against output), **[I]** inferred, **[T]** needs a test run.
Paths: `E/` = `solps-iter/modules/Eirene/src/`, `M/` = `solps-iter/modules/Eirene/Manual/tex/`, `B/` = `solps-iter/modules/B2.5/src/`.
The executable of the cases carries version `3.0.10a-8-g72b8771b`, the same as this source.

## Short answer
- It can be done without touching Eirene. Arriving gas is read from `fort.44` (per surface, species and stratum); returned gas goes back as extra or changed strata on the gates.
- Two things need care: (1) D atoms are 55-80 % of the particles that arrive at the gates (estimate, section 5), so a D2-only hand-over at the gates is not enough; (2) there is no signed momentum tally on surfaces, so the drift along the gate must come from the cells next to it.

## 1. Source on a gate
- NEMODS=116 **[C]**: 6 = flux of a drifting Maxwellian through the surface, 1 = temperature is SORENI [eV], 1 = drift is SORVDX/Y/Z [cm/s] (`E/particle-tracing/eirmod_locate.F` 1137-1177, call 1345-1382; `M/chap2b7.tex` 786-1000).
- The drift is given in the global axes: x = R, y = Z, z = toroidal **[C]**. The normal drift changes the velocity distribution, the prescribed flux stays the same **[I]** (weights are normalised).
- SORCOS **[C]**: 1 means "not used" here (becomes 0.5 in `prep_strata.f` 20-32; only other values re-sample the angle, `eirmod_locate.F` 1371). Keep it at 1: any other value destroys the drift direction.
- SORLIM=202 **[C]**: uniform in x between SORAD1 and SORAD2 [cm], y follows from the surface, uniform in z between SORAD5 and SORAD6. SORIND is only for step functions: not used.
- SORIFL **[C]**: 1000 = launched against the surface normal, 2000 = launched along it (`eirmod_locate.F` 300-325, 762-822; `M/chap2b7.tex` 613-626). It is needed because ILSIDE=0 does not fix a side.
- Normals: (dZ, -dR)/L, to the right of P1->P2 (`eirmod_timea.F` ~253-264) **[C]**. Gate 104 (0.73, 0.69), gate 105 (-0.51, 0.86): both point to the **plasma** (own calculation; agrees with the drift case). So 1000 = into the sub-divertor (present cases), **2000 = to the plasma (returned gas)**.
- Splitting a gate **[C]** (`E/startup-routines/read_json.F` 3217, 3269-3330):
  - per substratum: share SORWGT, position SORAD1-6, SORIFL, surface;
  - per stratum only: SORENI, SORVD*, NEMODS, NPTS, flux.
  - So substrata give a flux profile along the gate. Own temperature or drift per piece needs more strata.
- Flux **[C]**: `userfluxparm(1,1)` in `b2.neutrals.parameters` sets it (`B/sources/b2mod_eirene.F` 841/886), in **D atoms/s = 2 x molecules/s**. Checked: strata 8 and 9 give exactly half as absorbed D2. Zero flux switches the stratum off (`eirmod_infcop.F` 1791-1812).
- Maximum number of strata **[C]**: DEF_NSTRA = 73 (`B/modules/b2mod_dimensions.F` 15,30,33); EIRENE itself is dynamic.
- To add a stratum: `eirene.input.json` NSTRAI, one more INDSRC, one more STRATA entry, longer TRCSRC/PLTSRC lists **[I]**; `b2.neutrals.parameters` NSTRAI and one more value in every per-stratum array (CRCSTRA 'C', RCSTART/RCEND, RCFE, RCFI, recyc, userfluxparm, species_start/end, ...; list in `B/documentation/b2cdcn.F` 40-231) **[C]**. Old saved sources and fort.10/11/13 with another count may have to be removed **[T]**.

## 2. What arrives at a gate
**fort.44, by default** (`E/.../eirmod_wneutrals.F` 540-640; `solps-iter/doc/solps/solps.tex` 5054-5072) **[C]**, per surface and species, total `(0)` and per stratum `(1..NSTRAI)`:

| name | meaning |
|---|---|
| wldna, wldnm | arriving D atoms, D2 molecules [particles/s; a molecule counts as one] |
| ewlda, ewldm | their mean energy [eV]; energy flux = wld x ewld x e |
| wldra, wldrm | leaving atoms, molecules [particles/s] |
| wldnek | net kinetic power [W] |

- Per stratum means the gas is already separated: strata 1-7 = from the plasma side, 8 and higher = our own sources.
- **Momentum**: no surface tally **[C]**. Two estimates:
  - Cells next to the gate, `fort.46`: density, energy and momentum density in x, y, z (pdena/m, edena/m, vxdena/m, vydena/m, vzdena/m; `tables.tex` 1345ff), summed over strata **[C]**. If all sub-divertor walls absorb and the own sources are off, the cells just inside the gate hold only arriving gas, so this gives density, drift and energy of that stream **[I]**.
  - Normal part: surface spectrum with ISPTYP=3 (weight x speed x mass) and bins in the cosine of the angle; sum of cosine x value = normal momentum. The reader prints "WRONG TYPE OF SPECTRUM" but goes on **[I, T]**.
- **Spectra on surfaces** (block 10, `read_json.F` 3965-4175; `M/chap2b10.tex` 340-440) **[C]**:
  - NSPS>0 linear bins, <0 logarithmic, SPCMN-SPCMX in eV; values per eV (A/eV or W/eV); incident particles only.
  - The JSON key is **ISPCOPT** (manual: ISPOPT). ISPCOPT=1 = cosine of the incidence angle, use SPCMN 0, SPCMX 1.
  - **ISPLDEG is never read by the JSON reader**: ISPCOPT=2 (Legendre series) has an undefined degree. Do not use it. (Correction to the note `2026-12-24-coupling-to-eirene.md`.)
  - Printed in `run.log` with NSPCPR=1; per stratum with NFILE ending in 1 (5801) and TRCSRC true.
  - Cosine spectra are only reliable on ILIIN=1 surfaces; on transparent ones the normal is old (`eirmod_addcol.F` 301-316).

## 3. Absorbing surfaces
- RECYCT=0 absorbs everything. Molecules: weight x (1-RECYCT) is pumped (`E/particle-tracing/escape.F` 1238). Atoms: fast reflection is capped by RECYCT (`E/surface-processes/eirmod_reflec.F` 715) **[C]**. RECYCF=0 is harmless but not needed.
- "PUMPED FLUX" table: amperes of particles, so D2 rows are molecules; the total counts D2 twice **[C]**. Checked: wall 58 gives 16.378 A both ways, gate 104 166.7 A.
- CHANGES per species overrules RECYCT and RECYCF (`read_json.F` 3060-3105) **[C]**.
- ILIIN=1, ILSIDE=0 works from both sides (`M/chap2b3b.tex` 327-330) **[C]**.
- One side only **[C from source, T in a run]**: with these normals **ILSIDE=-3**, ILIIN=1, RECYCT=0 absorbs gas from the plasma and is invisible for gas from the sub-divertor (`eirmod_addcol.F` 127, 403-408), with no tallies for that direction. ILSWCH stays 0. Avoid +-1 (wrong side is absorbed).
- Particles born on a gate leave to the side set by SORIFL and are not caught at birth (seen in the existing cases) **[C]**.

## 4. Transparent counting gate
- **ILIIN=-2** counts both directions separately, per species and stratum (`M/chap2b3b.tex` 303-324; `escape.F` 895-915) **[C from source, T]**:
  - sub-divertor -> plasma (along the normal): wldna/wldnm, energy ewlda/ewldm;
  - plasma -> sub-divertor: wldra/wldrm with a **minus sign**; its mean energy is not given separately. Swapping P1 and P2 swaps the roles.
- ILIIN=-3 gives only the net flux; -1 and 0 give nothing. Every crossing counts, so gas that goes back and forth is counted each time.
- This gives the reference for the hand-over in one run with open gates.

## 5. D atoms matter
- run1-run10 have no gate surfaces. Exact from fort.44, all sub-divertor walls: D is 25 % of the particle hits in run1, 21 % in run5, 14 % in run10. Mean energy: D 36 eV (run1) to 6 eV (run10); D2 0.28-0.36 eV **[C]**.
- At the gate lines, estimated from fort.46 (one-way flux of a drifting Maxwellian per cell) **[I]**, D share of arriving particles:

| gate | run1 | run2 | run3 | run4 | run5 | run6 | run7 | run8 | run9 | run10 |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | .79 | .76 | .73 | .69 | .67 | .66 | .64 | .64 | .62 | .58 |
| 2 | .81 | .79 | .77 | .73 | .71 | .67 | .65 | .63 | .57 | .55 |

- The same estimate on the nocoll case gives 1.58e22 against 1.44e22 D/s in fort.44: about 10 % too high in total, the split over the two gates is less good.
- Fast atoms reflect and do not leave diffusely, so the exit table (view factors) does not hold for D itself.
- **Way out [I, T]**: let EIRENE follow the atoms (D: RECYCT 1, RECYCF 1) and absorb only molecules (D2: RECYCT 0). D is re-emitted thermally as D2, which is absorbed at its next wall hit. The table then applies to that D2 list. Atoms must be able to pass the gate in both directions, so the gate must be open to D.
  ILSIDE=-3 is not enough (reviewer, eirmod_addcol.F 127): D from the plasma side would hit the gate and never enter the sub-divertor.
- **The D shares above are not representative**: run1-run10 use a fixed 10 % reflection (RINTEG = EINTEG = 0.1) instead of the TRIM table, see 2026-12-24-atoms-in-view-factors.md.

## 6. Smallest test (from a copy of `shielded_kn2p5_nocoll`)
**(a) First hits on absorbing walls**
1. `eirene.input.json`, SURFMODS: append a copy of SURFMOD_2_TUNGSTEN_812K with `"NAME": "SURFMOD_7_FIRSTHIT"`, `"RECYCF": 0.0`, `"RECYCT": 0.0`, `"CHANGES": []`. A new model is needed: SURFMOD_2 is shared with plasma-side walls.
2. SURFMOD_5_GATE1 and SURFMOD_6_GATE2: `"RECYCT": 0.5` -> `0.0`.
3. `eirene_add_surfaces.input.json`: `"SURFMOD": "SURFMOD_7_FIRSTHIT"` for surfaces 39-73, 75-81, 89-102.
4. Plasma strata off, as in shielded_kn2p5_coll: TARGETS `"NPTC": 100` -> `0` (5x), strata 6 and 7 `"NPTS"` -> `0`, SOURCES `"AMPTS": 50.0` -> `1.0`.
5. Read wldnm(8), wldnm(9); multiply with the exit table (`collisions/coupling.py`); compare with the finished nocoll run:
   - D2 absorbed on 58-65 [A]: 16.378, 18.512, 19.115, 19.230, 25.514, 24.991, 24.302, 22.984;
   - arriving D2 [molecules/s]: gate 104 1.701e21 (stratum 8), 3.313e20 (9); gate 105 3.312e20 (8), 1.425e21 (9).
   - **Expect a pumped fraction of about 0.3619, not 0.3604**: lumping the hits per EIRENE surface shifts it by +0.0014 (gates -0.0005, -0.0009; first_hit_eirene_surfaces.py).
   - Statistical noise with AMPTS 1 (1e6 histories per stratum): 0.0002-0.0005 (estimate of the reviewer).
   - Leave surfaces 74 (transparent) and 103 alone.
   - Use the gate and pump absorption (0.5; 0.3) of that run in the table. Its pump rows also contain the little gas from strata 1-7.

For real cases use the split by species instead of step 1 (names padded to 8 characters):
```
"RECYCF": 1.0, "RECYCT": 1.0,
"CHANGES": [{"VARIABLE": "RECYCT  ", "SPECIES": "D2      ", "VALUE": 0.0}]
```
Finer walls need more additional surfaces (NLIMI, limit DEF_NLIM 300); the effect on the triangulation was not checked.

**(b) Returned gas as sources on the gates**
1. Strata 8 and 9: `"SORIFL": 1000.0` -> `2000.0`, `"SORENI"` = temperature [eV], `"SORVDX"`, `"SORVDY"` = drift in R and Z [cm/s].
2. `b2.neutrals.parameters`: userfluxparm(1,1), values 8 and 9 = returned D atoms/s (2 x molecules).
3. Gates: RECYCT 0, RECYCF 0, optionally `"ILSIDE": -3`. Plasma strata on, with more histories (now 5000 each: noisy).
4. Pieces: gate 104 x = 245.0-255.9 cm, gate 105 x = 196.8-205.7 cm, by SORAD1/SORAD2 in substrata, or in extra strata 10, 11, ... for own temperature and drift.
5. Read wldna/wldnm(1-7) = newly arriving; (8 and higher) = returned gas that comes back. Repeat until it no longer changes.
6. Optional spectrum (NADSPC = number of entries, NSPCPR 1, NFILE 5801); the shift and plot keys are 0.0:
```
{"ISPSRF":104,"IPTYP":2,"IPSPZ":1,"ISPTYP":1,"NSPS":50,"ISRFCLL":0,"IDIREC":0,"ISPCOPT":1,"SPCMN":0.0,"SPCMX":1.0}
```

**Reference for (b):** the same case with open counting gates (`"ILIIN": -2`) and normal walls. Its fluxes in both directions must equal the exchanged fluxes.

## 7. Never tried in a run
Since tried (2026-12-24, coupling_test_*): absorbing walls and SORIFL=2000, both work.
ILSIDE=-3, ILIIN=-2, SORIFL=2000, extra strata, absorbing walls, ISPTYP=3 with ISPCOPT=1, the D/D2 split. Test (a) is the cheapest and does not depend on most of these.
