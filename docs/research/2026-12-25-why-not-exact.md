# Where the collision model stops being exact (2026-12-25, sizes measured 2026-12-26, corrected after review 2026-12-27)

**Short answer.** The derivation shows it without any simulation. Three steps lose exactness for good:
1. **One collision rate per pair of groups.** In reality fast pairs collide more often than slow ones.
2. **Every group is known to the others only by its density, flow, temperature tensor and heat flux.** The real distribution of its speeds and directions has more in it.
3. **Collisions inside a group are a relaxation, not collisions.** For the cold gas (group 0) this stays, however many groups there are. In a cold gas it is the only collision term.

Narrower groups repair none of the three completely, because groups divide the gas by *temperature*, not by speed or direction. So the model goes to a limit close to the exact solution, but not to the exact solution.
**How much it costs** (JT-60SA sub-divertor, pumped fraction): +1.3 % in cold gas at Kn 1, -0.65 % with a wide mix of temperatures at Kn 1, -1.2 % at Kn 0.3. No single step is larger than about 1 %.
No law of physics forbids an exact match. It needs the collision integral on the full distribution, which is far too expensive here (last section).

The exact solution here is the Boltzmann equation with the cross section table of `collisions/gas.py`, scattering evenly in all directions. The particle simulation solves that equation.

## The derivation
f(v) is the distribution of the velocities, g the relative speed of two molecules, k(g) = g Q(g) the rate of a pair, n, u, T density, flow and temperature.

### Start: the Boltzmann equation
    v . grad f = G[f,f] - f(v) * INT k(|v - v1|) f(v1) dv1
G is what the collisions make: every pair (v, v1) gives two products with the same mean velocity and the same relative speed, in a random direction.

### Step 1. Divide the gas into groups: exact
    f = SUM_i f_i ,     v . grad f_i = SUM_jl G_jl->i - f_i(v) * SUM_j INT k(|v - v1|) f_j(v1) dv1
Every product of j and l is given to one group. Whatever the rule, the sum over the groups is the Boltzmann equation again. So groups themselves cost nothing, with any width.
The flight between collisions stays exact too: the solver keeps the full distribution of every group there (up to mesh, directions and speeds).

### Step 2. One rate per pair of groups: not exact, never vanishes
    before:  f_i(v) * INT k(|v - v1|) f_j(v1) dv1            after:  f_i(v) * K_ij n_j
K_ij is the mean of k(g) over two Maxwellians, with weight g^2 because that gives the right exchange of momentum and energy (`groups.py:81`, `gas.py:74`). Inside a group it is the rate that gives the right viscosity (`groups.py:75`).
- **Dropped:** that a fast molecule collides more or less often than a slow one of the same group.
- **Exact only if** k(g) is the same for all speeds ("Maxwell molecules"). Real D2 is not like that.
- **Narrower groups do not help:** a gas of one temperature still has all speeds from zero to several times the mean.

### Step 3. Products from a few moments: not exact, never vanishes
With one rate, the Fourier transform F of the distribution gives the products exactly (Bobylev). s, evenly spread between 0 and 1, says how much of its own motion a molecule keeps:
    before:  F[G_ij](k) = K_ij * mean over s and direction of  F_i(k+) F_j(k-) ,    |k+|^2 = s |k|^2 ,  |k-|^2 = (1-s) |k|^2
    after:   a Gaussian for every s, with
             velocity     u_s = s u_i + (1-s) u_j
             temperature  T_s = s T_i + (1-s) T_j,  and the matching tensor and heat flux         (`groups.py:95-101`)
- **Kept exactly:** number, momentum, energy, stress and heat flux.
- **Dropped:** everything beyond that. The exchange never sees the real F_i, only its first moments.
- **Exact only if** both groups are Maxwellians at rest with respect to each other: then F_i(k+) F_j(k-) = exp(-(s T_i + (1-s) T_j) k^2 / 2m), which is one Gaussian at T_s.
- **Narrower groups do not help:** gas that has just come through a gate only moves inwards. That half distribution is no Maxwellian, also not when its group is very narrow in temperature.
- Checked by counting 4 million collisions (repeated 2026-12-26): velocity and tensor right within 0.7 % in all cases tried. For Maxwellians at rest nothing else is lost.
  For gas just through an opening the products have a third moment without trace of up to 0.18 (kT/m)^1.5 that our Gaussian does not have.

### Step 4. All products that reach a group become one Gaussian: vanishes only partly
    before:  SUM over pairs and s of Gaussians(u_s, T_s)        after:  one Gaussian with their total moments        (`groups.py:168`, `groups.py:182-187`)
- The spread in *temperature* within a group vanishes with narrower groups. So does the gradual division of the products (`groups.py:91`).
- Products with different *flows*, from different partners, are still melted together, also in narrow groups.

### Step 5. Collisions inside a group as a relaxation: vanishes for hot groups, never for the cold gas
    before:  G_ii - K_ii n_i f_i                after:  r (target - f_i)
The target is an ES-BGK Gaussian in group 0 (`dvm.py:223`) and a Maxwellian with a third of the heat flux in the others (`groups.py:77`).
- **Hot groups:** with narrower groups a molecule rarely meets one of its own group, so this fades away.
- **Group 0:** every wall sends its gas back into it, so most of the gas is there, with any number of groups. Without hot gas there is only group 0, and the model is plain ES-BGK.
- **What is dropped** follows for Maxwell molecules from the known decay rates of the Boltzmann equation. In units of the number of collisions per molecule:

| Feature of the distribution | Boltzmann | ES-BGK |
|---|---|---|
| Stress | 0.50 | 0.50 |
| Heat flux | 0.33 | 0.33 |
| Third moment without trace | 0.75 | 0.33 |
| Fourth, by direction | 0.88 | 0.33 |
| Narrow beam | 1.00 | 0.33 |

  ES-BGK gets stress and heat flux right by having **three times fewer** collisions, each of which wipes out everything. Gas that enters through a gate as a beam then flies about three times too far before it is scattered.
- **Exact only if** the gas is a Maxwellian, or in the two limits. In dense gas only stress and heat flux matter. In very thin gas there are no collisions. In between (Kn about 1) the error should be largest; here it was measured in cold gas at Kn 1 only.
  Gross and Jackson said the same of such models in 1959: right for the fluid properties, with their main defects towards free molecular flow.

### Does "converges to particle simulation as the ratio goes to 1" follow?
Only in the narrow case where it was tested: a **uniform** gas, **one collision rate** for all speeds, starting from **Maxwellians at rest**. Then steps 2, 3 and 5 are exact and only the temperature part of step 4 is left, which vanishes.
It does **not** follow for a room with walls and gates, for real D2, or for groups that drift. The docstring of `groups.py` said only "uniform gas"; it now names all conditions.
Measured in the room (wide mix, Kn 1): the pumped fraction goes 0.2695, 0.2704, 0.2708 with ratio 2, 1.41, 1.19. The exact value is 0.2722.

## How large is every step?
**Every step is at most about 1 %.** In cold gas the relaxation inside the group (step 5) is nearly everything. With hot gas the products (steps 3 and 4 together) cost most.
Steps 2 and 5: measured with a particle simulation in which the steps are switched on one after the other. Steps 3 and 4 together: our solver, which has all steps on, against the simulation with only 2 and 5. Change in %, each step on top of the one before (so the sizes depend a little on the order).
JT-60SA sub-divertor, cross section of `gas.py`, groups a factor 1.41 apart. "Wide mix": the flux shared equally by gas of 300, 1000, 3000 and 10 000 K.

**Pumped fraction**

| Step | Cold gas, Kn 1 | Wide mix, Kn 1 | Wide mix, Kn 0.3 |
|---|---|---|---|
| 2. One rate per pair of groups | +0.16 +- 0.04 | 0.0 +- 0.05 | -0.4 +- 0.05 |
| 5. Relaxation inside a group | **+1.1 +- 0.05** | -0.2 +- 0.05 | 0.0 +- 0.05 |
| 3 and 4. Products from a few moments, one Gaussian per group | does not exist | **-0.45 +- 0.1** | **-0.7 +- 0.2** |
| **All: our solver against the exact simulation** | **+1.3 +- 0.05** | **-0.65 +- 0.1** | **-1.2 +- 0.2** |

Step 3 alone, less certain: about -0.2 to -0.3 % at Kn 1 (one run of the reviewer, which makes 0.26 % energy). At Kn 0.3 the two cannot be separated yet.

**The rest: gate 1 / gate 2 / mean density / mean temperature.** Fractions within about 0.1, density and temperature within about 0.2.

| Step | Cold gas, Kn 1 | Wide mix, Kn 1 | Wide mix, Kn 0.3 |
|---|---|---|---|
| 2 | -0.1 / 0.0 / +0.1 / 0.0 | 0.0 / -0.1 / 0.0 / -0.1 | +0.2 / +0.1 / +0.2 / -0.4 |
| 5 | -0.5 / -0.2 / +0.7 / 0.0 | 0.0 / +0.1 / -0.3 / +0.1 | 0.0 / 0.0 / -0.2 / 0.0 |
| 3 and 4 | - | +0.35 / -0.1 / -1.0 / +1.1 | +0.6 / +0.15 / -2.3 / +2.5 |
| Our solver | -0.5 / -0.3 / +0.9 / 0.0 | +0.45 / 0.0 / -1.25 / +1.1 | +0.9 / +0.3 / -2.3 / +2.0 |

**What matters**
- **The two effects have opposite signs.** Cold gas alone is pumped too well, gas with a hot part too little. In a real case with a little hot gas they partly cancel, which is luck.
- **Step 5 does not simply add up.** It is +1.1 % in cold gas but at most 0.2 % in the wide mix. Why was not looked into.
- **Is it worth removing? Not now.** The cross section itself is known only within 25 % to a factor 2 between 1 and 100 eV, and EIRENE's own collision model is 2-5 % off against the same simulation (2026-12-25-model-comparison.md).
  If anything, step 5 in the cold gas: it is the largest single step, concerns one group only, and has a published remedy (more decay rates, last section). Steps 3 and 4 need the full distribution of both partners, so nearly the full collision integral.
- **Another test gives the same order:** a box without gates with a hot beam, against the particle simulation of a reviewer. Rms density error 0.6 % at Kn 1 and 1.9 % at Kn 0.3; here 1.3 and 2.4 %.
  There narrower groups help much at Kn 0.3 (1.9, 1.2, 0.65 % for a factor 2.8, 2, 1.5). Here they helped little at Kn 1 (0.2695, 0.2704, 0.2708).

**How far to trust it**
- Error bars: statistics, and the spread between two cell sizes (12 and 7 mm), time steps (a factor 2 to 4) and random numbers. The cold case rests on one long run per step, with a shorter one on 7 mm cells that agrees within 0.2 %. The 7 mm runs at Kn 1 were still filling (0.2-0.3 % less out than in), so they confirm no better than that.
- **Steps 2 and 5 stand clear of the numerical error where they are 0.2 % or more.** Steps 3 and 4 together too. Not each by itself.
- **The solver does solve its own model.** An independent program of the reviewer takes the moments of the solver as fixed and follows molecules through the equations. It gives back the solver's state.
  Repeated with other random numbers. Kn 1: pumped 0.2705 against 0.2704, temperature 480.5 against 480.7 K. Kn 0.3 (six runs): 0.3322 +- 0.0004 against 0.3322, 566.6 against 566.8 K. That is why the solver can stand for "all steps on".
- The exact simulation at Kn 0.3 still shifts by 0.2 % between the two longest time steps; below that no change was seen (0.3356, 0.3364, 0.3360 +- 0.0003 for a time step of 0.5, 0.25 and 0.1). All steps shift with it, so their sizes do not.

**Corrected on 2026-12-27, after review:** the first table gave step 3 as -0.5 / -0.95 % and step 4 as -0.15 / -0.35 % (Kn 1 / 0.3), and called a gap of 0.3-0.4 % between solver and particles "cause open".
Those four numbers are withdrawn: the gap was a mistake in the test simulation (`settle` in `step_dsmc.c`). It gives the surplus of momentum and energy of drawn molecules back to the next draws in the cell, whatever their group.
Every run with modes 111 or 112 has it. Relaxation alone (110) gives the same without it, so steps 2 and 5 stand.
**The repair is not finished.** Test: with the moments fixed at the solver's values the particles must return the solver's state (0.27043 and 480.7 K at Kn 1; 0.3322 and 566.8 K at Kn 0.3). Two versions were tried, neither passes both:

| Surplus given back to | Kn 1: pumped, T | Kn 0.3: pumped, T |
|---|---|---|
| the molecules drawn in the same cell and step | 0.2708 +- 0.0001, 481.2 | 0.3350 +- 0.0003, 569.2: fails |
| later draws of the same group | 0.2699 +- 0.0001, 478.5: fails | 0.3320 +- 0.0003, 567.8 (density 1.6 % low) |

Missing: a way to draw velocities that keeps momentum and energy without changing the answer. Until then do not use modes 111 and 112. Both versions are in `claude_keep/exactness/unfinished/`.

**Corrected on 2026-12-26: the first runs had two mistakes, and their numbers for steps 3 and 5 with hot gas are void.**
1. The relaxation came after the pair collisions but used the moments from before them. That lost a little energy in every step, and it added up. This was the "time step problem" at Kn 0.3 (0.3318 against 0.3341). In the right order: 0.3353 at the time step that gave 0.3318.
2. Groups with fewer than 30 molecules counted in a cell used old moments. In step 3 that lost 7 % of the incoming energy in a test. Now such pairs, and second collisions within one time step, are done as real collisions.
   They carry 2-9 % of the colliding energy at Kn 1 and 6-24 % at Kn 0.3, less with a shorter time step.
Void: all of `new/`, and in `out/` all `broad_*` runs with modes other than 000 or 100 (so also the comparisons with them in `det.txt`). Valid: `final/` (only modes 000, 100 and 110), 110 in `fixed/`, and in `out/` 000 and 100, for cold gas also 110.

## Shared with the particle simulation: right against it is not right for real D2
- **Scattering evenly in all directions.** Real fast molecules are deflected less. The table is chosen to give the right viscosity (up to 0.75 eV) or momentum transfer (above 1.3 eV).
- **The cross section itself:** its viscosity is 5-8 % above the measured one up to 600 K, and up to 19 % at 1500 K. Between 1 and 100 eV it is known within 25 % to a factor 2.
- **No rotation or vibration:** real D2 also takes up energy in rotation, and at high energy in vibration.
- **Walls:** everything comes back diffusely at the temperature of the wall.
- **No atoms:** collisions of D with D2 are left out.
None of these was measured here.

## Can the largest assumptions be removed?
- **The full collision integral** (fast spectral method: Wu et al. 2013, J. Comput. Phys.; Wu, Reese & Zhang 2014, J. Fluid Mech. 746, 53) removes steps 2 to 5 together. Our earlier estimate: about 1.6e7 velocity points per cell from 300 K to 13 eV, so not possible here. For cold gas alone the grid can be much smaller.
- **More decay rates than two** (Gross & Jackson 1959, Phys. Fluids 2, 432) removes step 5 bit by bit: every extra moment gets its own rate. Cost: more moments per cell, and the distribution can become negative.
- **A rate that depends on speed inside BGK** does not solve it: Mieussens & Struchtrup (2004, Phys. Fluids 16, 2797) find that realistic rates give the wrong heat conduction, and that rates with the right heat conduction are not realistic.
- Others see the same kind of error: Ambrus, Sharipov & Sofonea (arXiv 1909.11552) compare Shakhov and ES with particle simulation between plates and find differences of percents and more, depending on the flow and the density.

The papers of 1959, 2013 and 2014 were only read as abstract or search result. The one of 2004 was read (note of 2026-12-24 on hot molecules).

Scripts: `reference_checks/hot_molecules/step_dsmc.py` and `step_dsmc.c` (particle simulation in which steps 2, 5, 3 and 4 can be switched on one after the other: modes 000, 100, 110, 111, 112; the last two are not reliable yet, see the correction of 2026-12-27). Results: `/scratch/leuven/380/vsc38070/claude_keep/exactness/` (`log_final.txt`, `final/`; `steps.py` makes the differences).
