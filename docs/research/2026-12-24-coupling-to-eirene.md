# Coupling the reduced model to EIRENE (first notes, 2026-12-24)
Rule: the Eirene module in solps-iter is not changed. Everything below is meant to go through input files; none of it has been run in EIRENE yet.

## User's idea: trace in EIRENE to the first wall hit, then hand over to the reduced model
**Without collisions this is exact.** Walls re-emit diffusely, so a molecule forgets where it came from. The chance that a molecule which hits
panel i ends in the pump, or goes back through gate 1 or 2, is a fixed table: geometry, pump capture and gates only, not density, temperature or
drift of the inflow. Checked (reference_checks/first_hit_table.py, 233 panels, table in 2 ms from the view factor matrix of 2.3 s):
| Inflow | view factor model | same table x first hits per panel | first hits only per straight wall piece (24) |
|---|---|---|---|
| 300 K | 0.36054 | 0.36054 | 0.36485 |
| 1500 / 1000 K, drifting | 0.37514 | 0.37514 | 0.37875 |

Advantage over a hand-over at the gate: no assumption about the velocities at the gate, EIRENE does the first flight itself.
Input files only: sub-divertor walls that absorb everything (RECYCT = RECYCF = 0) give the first hits per surface in the pumped flux table;
the returning gas is a surface source on the gates. The walls have to be split finely enough (last column: 24 pieces give +0.004).

**With collisions** a molecule can collide before the first wall, and it feels all the others: no fixed table. Hand over at the gates, let
collisions/dvm.py do the whole sub-divertor (2-17 s), repeat. For a frozen gas background the response is linear again (as in EIRENE's own BGK iteration).

**Atoms.** In the SOLPS runs 1-10 an estimated 55-80 % of the particles arriving at the gates are D atoms (2026-12-24-eirene-gate-interface.md, section 5, under
review); the reduced models only know D2. The hand-over at the wall solves this: EIRENE follows the atoms, they recombine at the wall, and the D2 that is set free there goes to
the reduced model (dvm.solve(..., released=flux per panel)). Not included then: collisions between D and D2.

## Which Knudsen number
- EIRENE stops an atom at a charge exchange when mean free path / length < a set limit; length = one fixed number (L_MACRO)
  (Eirene/src/particle-tracing/eirmod_collide.F, "CONDENSATION"). B2.5 has the same choice per wall face with a blend between two limits, and prints the
  versions with the gradient length of Ti and ne next to it, but decides on L_macro (B2.5/src/modules/b2mod_recycle.F, "compute Knudsen number").
- Gradient length: Kn = (mean free path / Q) |grad Q|, Q = density, temperature, speed; limit about 0.05 (Bird, Boyd; search results only, papers not read).
  It says when a *fluid* model fails. It cannot tell that a gas is free-molecular: at uniform temperature it is 0 at any density.
- For "are collisions negligible": mean free path / size of the space. Own results (300 K): the view factor model is off by 0.3 % at Kn 30, 1.1 % at 10, 2.2 % at 5
  (Kn with the 45 mm gap).
- A switch per particle is not needed: the collision solver goes over into the view factor model at high Kn, and costs seconds.

## What EIRENE can report at a surface (manual, block 10, additional spectra; chap2b10.tex)
Incident flux and energy flux per energy bin, per species, and the angle of incidence (histogram of the cosine; the Legendre series does not work from the
JSON input, see 2026-12-24-eirene-gate-interface.md). Not: emitted flux, nor the direction along the surface. So density, temperature and drift normal to the gate can be had from input settings alone.

## Tests of the hand-over, without EIRENE (collisions/coupling.py)
**First hits per EIRENE surface** (58 surfaces of 2-5 cm; first_hit_eirene_surfaces.py), five inflows: pumped fraction off by 0.0006-0.0019, returned
fractions by at most 0.0027. The existing surfaces are fine enough.

**Gas at the gates described by a few numbers** (gate_exchange.py). True inflow: cold and hot gas together, at rest or with drift. Largest error of the pumped fraction,
Kn 2.5 and 0.5:
| Handed over per gate | at rest | with drift |
|---|---|---|
| flux, speed through the gate, energy | 0.009 | 0.025 |
| + speed along the gate | 0.009 | 0.008 |
| + energy spectrum (as sum of Maxwellians) | 0.0014 | 0.006 |

**Number of rounds** (exchange_rounds.py). Stand-in for the plasma side: it sends a fixed share of the returned gas back in. Rounds until the pumped flux is within 1 %:
| Share sent back (Kn 2.5) | plain repetition | with the earlier answers extrapolated (Anderson, depth 2) |
|---|---|---|
| 0.3 | 3 | 3 |
| 0.6 | 6 | 3 |
| 0.9 | 9 | 3 |

Kn 0.5 with share 0.6, extrapolated: 3. Idealised: no noise, and the plasma itself does not change. JET needed two rounds.

## Next
1. Test in EIRENE without collisions: absorbing sub-divertor walls -> table -> returned fluxes, against the finished nocoll runs. Needs a job (ask).
2. The same with collisions, joined at the gates. Number of rounds: exchange_rounds.py (stand-in for the plasma side).
3. What EIRENE's input can report and accept at a gate: 2026-12-24-eirene-gate-interface.md (separate agent).
