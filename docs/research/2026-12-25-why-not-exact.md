# Where the collision model stops being exact (2026-12-25)

**Short answer.** The derivation shows it without any simulation. Three steps lose exactness for good:
1. **One collision rate per pair of groups.** In reality fast pairs collide more often than slow ones.
2. **Every group is known to the others only by its density, flow, temperature tensor and heat flux.** The real distribution of its speeds and directions has more in it.
3. **Collisions inside a group are a relaxation, not collisions.** For the cold gas (group 0) this stays, however many groups there are. In a cold gas it is the only collision term.

Narrower groups repair none of the three completely, because groups divide the gas by *temperature*, not by speed or direction. So the model goes to a limit close to the exact solution, but not to the exact solution.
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
- **Exact only if** the gas is a Maxwellian, or in the two limits. In dense gas only stress and heat flux matter. In very thin gas there are no collisions. In between (Kn about 1) the error is largest.
  Gross and Jackson said the same of such models in 1959: right for the fluid properties, with their main defects towards free molecular flow.

### Does "converges to particle simulation as the ratio goes to 1" follow?
Only in the narrow case where it was tested: a **uniform** gas, **one collision rate** for all speeds, starting from **Maxwellians at rest**. Then steps 2, 3 and 5 are exact and only the temperature part of step 4 is left, which vanishes.
It does **not** follow for a room with walls and gates, for real D2, or for groups that drift. The docstring of `groups.py` said only "uniform gas"; it now names all conditions.
Measured in the room (wide mix, Kn 1): the pumped fraction goes 0.2695, 0.2704, 0.2708 with ratio 2, 1.41, 1.19. The exact value is 0.2722.

## How large is every step?
<!--T-->
**Provisional (23:30): the last runs, with a shorter time step, are still going.** Change in %, each step on top of the one before. Real D2 cross section, JT-60SA sub-divertor, groups a factor 1.41 apart.

| Step | Cold gas, Kn 1: pumped | Wide mix, Kn 1: pumped | Wide mix, Kn 0.3: pumped | Wide mix, Kn 0.3: mean density / temperature |
|---|---|---|---|---|
| 2. One rate per pair of groups | +0.16 +- 0.04 | 0.0 +- 0.1 | -0.4 +- 0.05 | +0.2 / -0.4 |
| 5. Relaxation inside a group | **+1.1 +- 0.05** | -0.2 +- 0.1 | 0.0 +- 0.05 | -0.2 / 0.0 |
| 3. Products from a few moments | does not exist | **-0.5 +- 0.1** | **-1.0 +- 0.2** | -1.6 / +1.1 |
| 4. One Gaussian per group | does not exist | -0.1 +- 0.1 | -0.3 +- 0.1 | -0.7 / +0.6 |
<!--/T-->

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

Scripts: `reference_checks/hot_molecules/step_dsmc.py` and `step_dsmc.c` (particle simulation in which steps 2, 3 and 5 can be switched on one by one). Results: `/scratch/leuven/380/vsc38070/claude_keep/exactness/`.
