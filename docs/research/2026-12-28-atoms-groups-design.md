# D atoms with temperature groups: design (2026-12-28)
Marks: **[read]** equation read in the source; **[abstract]** / **[snippet]** only that; **[own]** our own step.

**In short:** D gets temperature groups like D2. Every group of D and of D2 is a gas of its own, and every pair of groups collides as two gases of a mixture. What a collision makes is the published result for a mixture
of Maxwell gases with any masses. Nothing is fitted. It is an option; the present model stays the default.

## 1. Published ways to treat it
| Form | What it gives | Verdict |
|---|---|---|
| **Bobylev & Gamba 2006**, J. Stat. Phys. 124, 497 (arXiv cond-mat/0608397) [read] | the products of a collision between gases of any two masses, as a Fourier transform (their section 2). For equal masses it is what our D2 groups use | **taken** for what comes out of a collision |
| **Bobylev et al. 2018**: one term per pair of gases, exchange of momentum and energy as in the Boltzmann equation [read, equations 9-16 of arXiv 2505.19735] | keeps number, momentum, energy per pair; any number of gases | **taken** for how many collisions (as now) |
| Andries, Aoki, Perthame 2002 [not read; via reviews] | one target per gas, for all partners at once | no: one target per gas is the fault to be repaired. It has a property we want: two halves of one gas behave as the whole (here tested, not proven) |
| Haack, Hauck, Murillo 2017; Klingenberg, Pirner, Puppo 2017 [abstract] | one term per pair, free parameters in the exchange | same family as Bobylev 2018, with choices left open |
| Haack et al. 2021, J. Stat. Phys. 184, 31 [abstract] | collision rate that depends on the speed of the particle, conservative, H-theorem | would remove "one rate per pair of groups"; needs a minimisation per cell and pair. Not now |
| McCormack 1973 | right stress and heat flux for a mixture, small deviations | its coefficients stay in, as now |
| BGK for reacting mixtures (Groppi & Spiga 2004; arXiv 2407.07129 [read in part]) | particles change species in a collision, one term per reaction | same bookkeeping as "a product changes group"; nothing else needed from it |
| Groups for fast particles that slow down (Stamnes et al. 1991, as in groups.py) | the sorting of products over groups | taken, as now |

I found no paper that puts groups of the same gas and a second gas together in one such model. **So the parts are published, the combination is ours**, as it already was for D2 alone.

## 2. Equations
D has groups i = 0 ... N-1, D2 groups j = 0 ... N-1, with the **same limits**: a factor `ratio` apart, in units of the local temperature of D2 group 0. Each has density, flow, temperature, stress and heat flux.

**Collisions per volume:** K n_i n_j, K = mean of g Q(g) with weight g^2 over the relative speeds (as now: exact exchange of momentum and energy between two Maxwellians at rest).

**Products.** For a particle of mass m that meets one of mass M: a = M / (m + M), b = m / (m + M). With s evenly spread between 0 and 1 (Bobylev & Gamba, their s is our 1 - s):

    alpha = b - a + 2 a s,   gamma = 2 a (1 - s),   beta = 4 a^2 s (1 - s),   D = u_m - u_M
    velocity      alpha u_m + gamma u_M
    temperature   T_m + 4 a b (1 - s) (T_M - T_m)                                        for D on D2: 0 to 8/9 of the way to the partner
    variance      k T / m + (alpha^2 - beta/2) dev_m + (gamma^2 - beta/2) dev_M + beta (|D|^2 - D D) / 2
    heat          alpha (alpha^2 + beta) heat_m + gamma (gamma^2 + beta) heat_M + 3 beta (alpha dev_m - gamma dev_M) D

The first lines are read; the last two I derived from the same transform [own], and checked against 4 million pairs drawn at random, skewed and slanted: equal within the noise. With a = b = 1/2 they are the lines in `groups.exchange`.
- **A slow D that hits cold D2 now stays slow, a fast D loses energy step by step, and a D2 that was hit hard becomes a hot D2** instead of warming all D2 around it. Those are the two faults named in atoms-results.
- Every product goes to the group in whose range its temperature is, by the rule of `groups.exchange`. **[changed after the review, see below]**
- **Stress and heat flux:** McCormack's coefficients differ a little from the above when the rate depends on speed. The difference is added, the same at every s, so that the sum over all groups is what `atoms.Pair` gives now.

**D with D:** other groups: as above with equal masses. Own group: ES-BGK with the viscosity of D, as now. **D2 with D2:** unchanged.

**Walls.** What is not reflected or pumped comes back as half a D2, in D2 group 0. Reflected D of group i, per panel: a stream with a mean energy E; it goes to the group of the temperature E / 2k (the mean energy with which a
gas at T crosses a surface), with the same gradual division. Every reflected atom keeps its own speed. This is our choice [own]; whichever way it is divided, the sum over the groups flies the same.

**Solver.** D groups are swept with atomsweep.c in the inner loop of the hot D2 groups; D2 group 0 is solved by dvm.solve as now, with the hits of D and of hot D2 together as "partner".

### Change after the review (2026-12-28, evening): which group a product goes to
**Was:** by its temperature alone. **Now: by its mean energy, seen from the flow of D2 group 0 at that place.** Expressed as a temperature: T + m |u - u0|^2 / 3k, u0 = flow of D2 group 0. Written down before the new cases were run;
the fault itself was found by the reviewer on new2 and mine1, so those two are no test of it.

**Why, from what a group is.** A group is one label for a stream of gas between two collisions. Three things have to hold:
1. **A free flight must not change the label.** Gas that comes through a gate at T has, right behind it, a flow and a lower temperature, because only one half of the directions is there. The mean energy stays that of T, the temperature does not.
   Inflow and reflected atoms were already labelled by energy for that reason. Products were not, so a stream lost its label at its first gentle collision and went to a colder group without having lost energy.
2. **Gas in equilibrium with D2 group 0 is in group 0**, however fast the two flow together. Else the fluid limit (one group each, right viscosity, conduction and diffusion) is lost. Energy seen from the walls fails here when the gas moves:
   the flow energy of a gas at the speed of sound is half its temperature.
3. **The same answer for every observer.** Collisions do not know the walls. The energy in the room depends on the observer, the energy seen from u0 does not.

Temperature alone meets 2 and 3, energy seen from the walls (the reviewer's version) meets 1, **energy seen from u0 meets 2 and 3 exactly and 1 as well as the limits themselves do**: those are in units of the local temperature of group 0, so
they already belong to that gas. In a room u0 is a few hundred m/s, next to 5000 m/s and more of the hot D.

**The energy of a product** follows from the equations above. It is a straight line in s:
E(s) = T_m - 4 a b (1 - s) (T_m - T_M) + (m / 3k) (|alpha w_m + gamma w_M|^2 + beta |D|^2), w = u - u0, from E(0) = T_m - 4ab (T_m - T_M) + (m / 3k) |(b - a) w_m + 2 a w_M|^2 to E(1) = T_m + (m / 3k) |w_m|^2.
So the rule for the division stays as it is, with E(1) - E(0) for the gap. The reviewer used 4ab times the difference of the two energies: the same for equal masses, for other masses it misses - 4 a (b - a) w_m . w_M.

**Units.** Products: temperature of D2 group 0 in that cell. Inflow and reflected atoms: temperature of the coldest wall, because the local one is not known before the solution, and because no choice of units survives a flight through gas of another
temperature. It changes which group an atom starts in where the gas at a wall is much warmer than the coldest wall. Nothing is lost by it, but the resolution is less there. To be measured: reflected atoms in local units.

**Rounds (added 2026-12-29, numerical only):** near a fluid the rounds with mixing wander and do not settle. `atoms.solve` then starts again with 30 sweeps of all groups per round and no mixing. Same equations, same solution.

**Unchanged:** number, momentum, energy of every pair of groups (only the place where a product is counted changes); sums over the groups = `atoms.Pair`; everything of D2 with D2 (`groups.exchange` sorts by temperature alone, so model-v3 stays
as it is). The same two gases of D2 are therefore sorted by two rules, depending on what hit them. That is an inconsistency we know; the same change there would be a separate option.

## 3. Conserved, by construction
Nuclei; momentum and energy of every pair of groups (D gives what D2 gets, sums over s are exact for the two Gauss points); nuclei, momentum and energy of the inflow; energy at reflection.
Not guaranteed, as now: a distribution that is positive everywhere, and an entropy that only grows.

## 4. What it must reduce to
| Case | Must become | How checked |
|---|---|---|
| no D | the present D2 standard model | the same call: to the last digit |
| option not used | the present atoms model | same code path: to the last digit |
| one group each | the present atoms model | products summed over s = `atoms.Pair`, to rounding; all gas near one temperature is handed to the present solver |
| no collisions | flights only | equal to the present solver |
| a trace of D | D2 as without D | limit test |
| D2 split in two "gases" of equal mass | the same gas | uniform gas and plates |

## 5. Checks and when to drop it
Fourteen cases of atoms-results, Ne-Ar plates, conservation, and at least two cases chosen after the code is finished. **Dropped if:**
1. anything in sections 3 or 4 fails and is not a mistake in the code;
2. the pumped nuclei get worse than 2.5 % in any of the cases, or on average worse than now;
3. the D2 density error in hot, mine1 and mine2 (11 to 12 % now) and the D density error in mine1 (15 %) do not at least halve;
4. narrower groups do not settle, or move away from the particle simulation;
5. it costs more than about ten times the present model.

## 6. Known in advance, not repaired by this
One rate for all speeds in a pair of groups; products known by a few moments only; the relaxation inside a group (note why-not-exact: together about 1 % for D2). A product has one mean energy per value of s, so cold fast beams in dense gas stay a weak point.
Shared by model and particle simulation, so never visible in this comparison: cross sections, even scattering, cosine law.
