# Round 1: view factors with a gas that absorbs and re-emits (characteristics, gather, exchange factors)

Labels: **[read]** = I read the relevant part of the full text; **[part]** = only the parts found by text search;
**[abstract]**, **[snippet]** = not more than that. "I conclude" and "own estimate" are mine, not the literature's.
k is the scaled Knudsen number, k = (sqrt(pi)/2) Kn. Paper codes such as [TC08] are resolved in section 6.

## 0. Short answer
- The "gather" method is real and published, under other names: **integral equation (integral formulation) of the
  BGK model**, **integro-moment method (IMM)**, and "integral form along backward characteristics". The time-dependent
  relative is called **semi-Lagrangian**.
- It has been used for rarefied gas with diffuse walls: planar 2D around obstacles (non-convex) for k 0.1-5, axisymmetric
  for k 0.02-10, with about 3 stable digits or better. This is for the **linearized** BGK equation.
- Without collisions the equations of [TC08] become the 2D view factor equations. So it is a true extension of our model.
- Plain iteration gets very slow at low Kn. The matrix itself stays well conditioned in my 1D estimate, so a direct or
  Krylov solve could avoid that. I found nobody who tested that for a 2D rarefied gas with pumps and gates.
- The main open point is nonlinearity: the collision rate depends on the density that is being solved for.

## 1. The method
### 1.1 In plain words
In the current model a molecule leaves a wall and flies straight to another wall. With BGK collisions, part of
the molecules is stopped on the way with probability 1 - exp(-distance/free path). The stopped molecules are sent out
again from that point in the gas with a Maxwellian that has the local density, velocity and temperature. So the gas acts
like extra "panels" in the volume. The unknowns are the wall emission and, in each gas cell, density, velocity (2) and
temperature. All unknowns that see each other are coupled through a factor "geometry x survival probability".

### 1.2 Four ways to compute it
| Family | Unknowns stored | How the coupling is computed |
|---|---|---|
| Macroscopic integral equation, IMM | n, u, T per cell + wall emission | exchange kernel integrated over speed beforehand; no velocity grid |
| Gather / backward characteristics | same (velocity distribution only temporarily) | per point: many directions and speeds, integrate the re-emission back along each ray |
| Long / short characteristics (MOC) | same, or the full distribution | rays swept through the mesh, cell by cell; no matrix |
| Exchange factors: zonal, collision probability, TEP/GTNEUT | flux per zone or cell face | matrix of probabilities, one linear solve |

### 1.3 Key equations
- **Macroscopic form, [TC08] Eqs. 65-70 [read]**, linearized BGK, 2D, diffuse walls. For the gas moments [omega,u,tau]
  at y: (1/(pi k)) * integral over D(y) of (1/r) K(r/k) [omega,u,tau] dy*  minus  (1/pi) * integral over L(y) of
  (r.n/r) K_w(r/k) kappa_w dl. Here D(y) and L(y) are the gas and the walls **visible from y** (their Fig. 3). Eq. 66 is
  the same for the wall emission kappa_w; its wall-wall kernel is (r.n)(r.n)/r * J2(r/k).
  J_n(x) = integral_0^inf xi^n exp(-xi^2 - x/xi) dxi (Abramowitz functions, Eq. 70).
  I conclude: for k to infinity J2 is constant and the wall-wall term is the normal 2D view factor kernel.
- **Gather form, [TTT25] Sec. 4.1 [read]**: distribution at (x, zeta) = wall value x exp(-s_w/(k zeta)) + (1/(k zeta)) *
  integral_0^s* exp(-s/(k zeta)) G ds, with G = omega + 2 zeta.u + (zeta^2 - 3/2) tau. Moments are taken numerically
  and the whole is iterated.
- **Interface current form (GTNEUT), [M04] Eq. 7 [read]**: face flux = transmitted + collided and escaped + volume source;
  transmission from the Bickley function Ki3 (Eq. 3), escape probability from a fitted formula (Eq. 10).

## 2. The 11 questions
**Q1. Which equation?**
- Macroscopic form and gather form: linearized BGK [TC08, TTT25 read; Hattori 2024, abstract]. IMM is stated for "linear
  kinetic model equations" [VVS08 abstract]. [TC08] says the elimination of the velocity distribution works for the
  linearized BGK operator with diffuse reflection.
- Nonlinear BGK along characteristics: shown, but with a velocity grid [ATAG01 read; SL26 read].
- GTNEUT: linear, collisions with a fixed plasma only. "Neutral-neutral scattering collisions are not considered in the
  present version" [M04 Sec. 2.1]; also in [Z05 Eq. 1.1]. So **GTNEUT does not solve our problem**.
- KN1D: BGK self-collisions H-H and H2-H2, with a model it describes as similar to the one in EIRENE; conserves mass,
  momentum and energy per species for self-collisions [KN1D Eqs. 2.5-2.8, part]. 1D in space only.

**Q2. Tested Kn range and geometry (diffuse walls)?**
| Source | Method | Geometry | Kn or k |
|---|---|---|---|
| [TC08] | macroscopic integral | 2D array of cylinders, non-convex, periodic | k 0.1-5 |
| [TTT25] | gather | thin disk in unbounded gas, axisymmetric | k 0.02-10 |
| Hattori 2024 [abstract] | linearized BGK, scheme not read | square cavity, sliding lid | small Kn included |
| [ATAG01] | characteristics + finite differences, nonlinear | 2D box, wall temperature ratio 2 | Kn 0.005-5 |
| [SL26] | semi-Lagrangian, nonlinear | 1D Fourier/Couette; 2D orifice | 1e-2 to 1e2; 4e-3 to 0.6 |

Our range (Kn 0.1-30 on the gap) is covered. Our geometry (many corners, long and short views, pump, gates) is not.

**Q3. Error, against what?**
- [TC08]: 3 grids agree to about 3 digits (Table I); within 0.5% of the slip-Stokes result at k = 0.1 (r_c = 0.25, 0.3).
- [TTT25]: drag changes by 2.3e-8 to 2.7e-5 with a doubled space grid (App. B). Correct free-molecular and Stokes limits.
- These are errors of the numerics **within BGK**. Against DSMC (error of BGK itself):
  - [SL26]: H2 orifice at 300 K: mass flow of all BGK variants agrees with DSMC. Couette shear equal for BGK and DSMC.
    But BGK matched to viscosity gives the **worst temperature profile** at intermediate pressure, and a wrong heat flux
    in the continuum limit because Pr = 1.
  - [PV11] Table 2: linearized BGK, nonlinear BGK and DSMC orifice flow rates differ by 1-8% (section 4). The authors
    blame mainly the DSMC (noise, small domain), not BGK.
  - For the user's hypothesis: supported for mass flow and shear at nearly uniform temperature; **not** for heat
    flux and temperature. Diffuse walls do not repair the Prandtl number. The BGK agent should give the final word.

**Q4. Cost and iterations as Kn drops?** This is the weak point of plain iteration.
- No iteration count or CPU time in [TC08] or [TTT25]; the latter used a supercomputer and needed under-relaxation.
- The iteration is the same as the conventional iterative scheme (CIS), for which numbers exist:
  - [SU20] table "iteration", lid-driven cavity: 14 steps at delta = 0.1, 14 at 1, 99 at 10, 1823 at 100
    (Kn = sqrt(pi)/(2 delta)); GSIS needs 13-36.
  - [GSIS-edge] Table compare_GSIS1: 68, 189, 743, 2114 steps at Kn 1, 0.1, 0.01, 0.001; GSIS 38-79.
  - [DC23] Introduction: error per step falls as 1 - O(Kn^2). A small change per step then does not mean convergence.
- **Own estimate** (BGK shear flow in a 1D channel, 400 cells, error down to 1e-6):

| Kn (channel) | 10 | 1 | 0.3 | 0.1 | 0.03 | 0.01 |
|---|---|---|---|---|---|---|
| plain iterations | 8 | 31 | 106 | 519 | 4.4e3 | 3.7e4 |
| condition number of the matrix | 1.2 | 2.8 | 8.1 | 38 | 310 | 2300 |

  The mean chord of the sub-divertor is 0.17 m, so gap Kn 0.1 is about Kn 0.026 for the large volume: thousands of
  plain steps in the worst case (fewer with a pump, since molecules leave). The condition number is harmless for a direct
  solver, and moderate for GMRES. One linear, isothermal 1D mode only.
- In radiation, one linear solve is what is done: [B25] solves walls + gas in one system; condition number < 4 up to
  optical thickness 1, 59 at 10, 2.3e3 at 100; GMRES without preconditioner about 900 iterations at 100.
- Matrix size grows with (number of zones)^2, which "can become prohibitive" [WR read]; that is why neutron codes went
  from collision probabilities to MOC (no matrix stored).
- **Own estimate** for our geometry (0.119 m2, 4x4 blocks, coupling cut at 20 k): 0.15 GB at gap Kn 1, 0.5 GB at 0.3,
  0.6 GB at 0.1 with cells of one free path, 9 GB with half a free path, 121 GB at Kn 0.03 with half a free path.
  So storing the matrix is realistic to about Kn 0.1, and not below about 0.03.

**Q5. Mesh and velocity grid?**
- Macroscopic form: **no velocity grid**. Gas mesh needed, cells not much larger than the free path if the re-emission is
  taken constant per cell. [Z05, ZMS06] show the flat source is only good if the free path exceeds the cell size.
- Gather form: 195 x 64 points in space, 32 x 64 x (128 to 1024) velocities; the most angles at **high** Kn [TTT25].
- Nonlinear with grid: [ATAG01] 160x80 or 320x160 cells, up to 320x320 velocities; [SL26] about 40^2 velocities.

**Q6. Absorbing walls, pumps, open boundaries?**
- Pumps and partly absorbing walls: in GTNEUT (reflection/absorption coefficients, [M04] Eqs. 14-15) and the zonal method.
- Open boundary with given inflow: orifices in [SL26] and [PV11]; neither is an integral-equation code.
- In the 2D integral-equation papers I read: **not shown** (periodic or unbounded). I conclude it is a small step, because
  absorption only multiplies the emission of a wall, as in our current model. Not tested in what I read.

**Q7. Several species?** KN1D does H and H2 with mixed collisions, in 1D [part]. For the 2D integral form I found none.
GTNEUT: one species, more called "straightforward" [M04 Sec. 3.2.1].

**Q8. Noise?** None. The equivalent error is the ray effect (Q10).

**Q9. Open code?** GTNEUT (github.com/gt-frc/GTNEUT, also NeutPy) and KN1D (github.com/fsciortino/kn1d, port KN1DPy).
OpenMOC and DRAGON exist for neutrons (from memory). I found **no** open code of the integral-equation method for rarefied gas.

**Q10. What goes wrong according to authors and critics?** See section 3.

**Q11. Fit with the requirements of the brief**
| Requirement | Verdict |
|---|---|
| 1. Gates both ways, returning gas by species, speed, direction | Yes in principle: gather once along the rays that end on the gate. That gives speed and direction (I conclude). Not shown for a gate. |
| 2. Conserve particles and energy | **Not automatic.** [TC08] mass flow varies up to 0.25% between sections; used as accuracy check. Exact for scalar exchange factors with rows that add up to 1 ([B25] theorem unconditional_conservation); collision probability codes normalise [WR]. For the 4-moment BGK coupling I found no published equivalent. |
| 3. More species later | Possible (KN1D shows the model), not shown in 2D |
| 4. Smooth response | Yes: deterministic; linear for a fixed collision rate (I conclude) |
| 5. Warm start | Yes, if solved iteratively (I conclude) |
| 6. Equals current model without collisions | **Yes** for macroscopic and gather form with exact visibility. **No** for GTNEUT-type face fluxes (section 3). |

## 3. Limits and criticism
1. **Nonlinearity.** The macroscopic form was derived for small deviations from one uniform state. In our case the pump and
   the gates make the density vary, and the collision rate follows the density. Then exp(-distance/free path) becomes an
   integral along the ray that changes with the solution, and the kernels must be rebuilt or the rays re-traced at each
   outer step. The nonlinear BGK papers I read keep a velocity grid. I found nobody who did the nonlinear problem with
   exchange factors in 2D. Two cases must be kept apart:
   - fixed collision rate and temperature: linear in the unknowns, one solve;
   - own density in the collision rate, own temperature: outer iteration, number of steps unknown.
2. **Visibility.** [TTT25] (Introduction): the macroscopic form is accurate at the discontinuities and memory-efficient, but
   "considerably more involved in non-convex domains", because the visible region changes from point to point and needs
   "extensive problem-specific treatment". I conclude this is less serious here: `radiosity/visibility.py`
   (`visible_pieces`) already returns the exact visible pieces for any point in our polygon.
3. **Singular kernel.** 1/r in the gas integral. [TC08] removes it with polar coordinates around the point (Sec. III B).
   The solution is also less smooth at walls and corners (log singularity in 1D: Jiang & Luo 2016 [abstract]).
4. **Long reach of the kernel.** [TC08] cuts the integral at 21.8 k (k 0.1-0.15), falling to 7.9 k (k 0.8-5). My check: J1
   falls to 4e-6 of its start at 20 k. In real distance the reach is large, so the matrix is not very sparse.
5. **Ray effect.** A finite set of directions gives false jumps, worst at high Kn, damped by collisions [ZZX19]. They call
   the best angles "hard to be obtained in complex geometry", and state that IMM does not have the problem because
   it has no velocity grid. Radiation codes compute the wall part exactly and only the gas part with directions ("modified
   DOM", as cited in [ZZX19]). Our wall part is already exact, so that split fits (I conclude).
6. **GTNEUT-type face fluxes** forget the direction at each cell face (DP0). Errors versus Monte Carlo up to 40% in
   DIII-D L-mode; the higher-order version alone was worse (30-300%) until the neutral energy was also corrected; good
   agreement with all fixes [Z05, ZMS06]. The error in thin cells accumulates from face to face, which is exactly the
   free-molecular case. For us this family is a step back from exact view factors, except as a source of ideas.
7. **Semi-Lagrangian** schemes march in time and interpolate; the authors warn of conservation errors, mostly at low Kn [SL26].
8. **Negative values** if the mesh is too coarse, in KN1D (Eq. 2.27 limits the mesh spacing) [part] and in normalised
   collision probabilities [WR].

## 4. Test cases with numbers
**T1. Pressure-driven flow through an array of cylinders, [TC08] Table I (grid II), -M_P. Best test: 2D, non-convex, diffuse.**
| k | 0.1 | 0.5 | 1 | 2 | 5 |
|---|---|---|---|---|---|
| r_c = 0.25 | 0.4191 | 0.2733 | 0.2661 | 0.2780 | 0.3160 |
| r_c = 0.30 | 0.2579 | 0.1759 | 0.1735 | 0.1828 | 0.2074 |

Needs periodic sides and a small body force/pressure gradient term. Minimum near k = 0.8-0.9.

**T2. Drag on a thin disk, [TTT25] Table drag2, h_D** (axisymmetric, so only for a gather code, not for our 2D kernels):
k = 0.02: 0.3160; 0.05: 0.7710; 0.1: 1.4815; 0.2: 2.7320; 0.5: 5.3814; 1: 7.7308; 2: 9.7148; 5: 11.3465; 10: 11.9809;
free-molecular limit 12.66.

**T3. Orifice, small pressure difference, [PV11] Table 2, flow rate W** (delta = rarefaction parameter; axisymmetric):
| delta | 0 | 0.1 | 0.5 | 1 | 2 | 5 | 10 |
|---|---|---|---|---|---|---|---|
| linearized BGK | 0.999 | 1.04 | 1.19 | 1.37 | 1.72 | 2.77 | 4.35 |
| nonlinear BGK | 1.00 | 1.05 | 1.21 | 1.40 | 1.76 | 2.80 | 4.32 |
| DSMC (Sharipov 2004) | - | 1.03 | - | 1.30 | - | - | 4.02 |

**T4. Box with a jump in wall temperature, nonlinear, [ATAG01]**: Kn 0.005-5, figures only.
**T5. Limits** (my checks): collisions off must give the current model to machine precision; closed box at one temperature must stay
uniform at every Kn; what enters must equal what is pumped.
**T6. 2D cavity and slit tables** (Naris & Valougeorgis 2005; Misdanitis et al. 2012): wanted, not read.

## 5. What it takes on top of the current model
Existing: exact visible pieces from any point, wall-wall view factors, wall-to-point moments in closed form, a triangle mesh
(`radiosity/visibility.py`, `viewfactors.py`, `moments.py`, `mesh.py`). Published ingredients in an order that can be tested:
1. **Damped view factors only.** Multiply wall-wall and wall-gas exchange by the survival factor (J2 and the K_w kernels).
2. **Gas-to-wall and gas-to-gas exchange** with the kernels K of [TC08] Eq. 68, polar integration over the visible pieces.
3. **Solve** walls + 4 unknowns per cell as one linear system, for a fixed uniform collision rate. Test T5, then T1.
4. **Conservation check** per cell and in total before trusting any result; decide then if normalisation is needed.
5. **Collision rate from the solved density**, outer iteration. Beyond the 2D integral-equation papers I found. To compare with
   EIRENE use its own rate (floor at 0.1 eV, brief section 5); below the floor it depends on density only (I conclude).
6. **Temperature**: the reference case is nearly isothermal (298.5 K at Kn 10, brief section 5), so it can wait. Much hotter
   inflow would break the linearization in temperature; the papers I read then use a speed grid.

Hard parts: step 2 (kernel integration), and step 5. If the matrix gets too big, the same equations can be applied without
storing them (gather along rays inside GMRES); or the kinetic step is kept and the iteration is replaced by GSIS.

## 6. Papers
**Read or partly read**
- [TC08] Taguchi, Charrier, Phys. Fluids 20, 067103 (2008), 10.1063/1.2937461. Open: Kobe Univ. 90000747. [read]
- [TTT25] Tomita, Taguchi, Tsuji, "Slow uniform flow of a rarefied gas past an infinitely thin circular disk", JFM,
  arXiv 2504.13493. [read]
- [ATAG01] Aoki, Takata, Aikawa, Golse, Phys. Fluids 13, 2645 (2001), 10.1063/1.1389283. Open: Kyoto 2433/39780. [read]
- [SL26] Willems et al. (KU Leuven), "A semi-Lagrangian method for the polyatomic ESBGK model", arXiv 2606.21191. [read]
- [ZZX19] Zhu, Zhong, Xu, ray effect in rarefied flow, arXiv 1909.01535. [read]
- [SU20] Su et al., GSIS, arXiv 1906.05280. [GSIS-edge] arXiv 2411.08575. [DC23] Dong, Cai, arXiv 2312.06191. [read in part]
- arXiv 2409.05895: GSIS for the DTT sub-divertor with pump. [read in part] See the note at the end of section 7.
- [M04] Mandrekas, GTNEUT, Comput. Phys. Commun. 161, 36 (2004), 10.1016/j.cpc.2004.04.009. [read]
- [ZMS06] Zhang, Mandrekas, Stacey, higher-order TEP, hdl 1853/9303; [Z05] Zhang, thesis, Georgia Tech 2005. [read in part]
- [WR] Wu, Roy, "A New Characteristics Algorithm for 3D Transport Calculations", CNS proceedings. [read]
- [B25] Bielefeld, exchange factors for radiation, arXiv 2512.22157 (preprint). [read]
- [KN1D] LaBombard, PSFC/RR-01-3 (2001), MIT 1721.1/93211. [part]
- [PV11] Pantazis, Valougeorgis, micro-orifice, MNF2011, Brunel 2438/6740. [part]

**Wanted from the user** (publisher closed to automated download; most important first)
1. Varoutis, Valougeorgis, Sharipov, "Application of the integro-moment method to steady-state two-dimensional rarefied gas
   flows subject to boundary induced discontinuities", JCP 227, 6272 (2008), 10.1016/j.jcp.2008.03.008 [VVS08]. The only
   direct comparison of cost between IMM and the discrete velocity method, over the whole Kn range (abstract).
2. Hattori, "Numerical analysis of a gas flow in a square cavity driven by spanwise lid motion...", Phys. Fluids 36,
   052006 (2024), 10.1063/5.0207347. Recent, 2D with corners as in our geometry.
3. Misdanitis, Pantazis, Valougeorgis, Vacuum 86, 1701 (2012), 10.1016/j.vacuum.2012.02.014. Nonlinear BGK slit flow:
   closest simple test for a gate or pump opening.
4. Naris, Valougeorgis, driven cavity, Phys. Fluids 17, 097106 (2005). Tables for 2D.
5. Aoki, Sone, Yano, flow between noncoaxial cylinders, Phys. Fluids A (1989). Numerical details of the 2D kernels.

## 7. Conclusion for this case
**Worth keeping as a candidate, in the macroscopic integral form (IMM / [TC08]), for gap Kn from free-molecular to about 0.1.**
It is the natural extension of the current model: exact without collisions, no velocity grid, no ray effect, no noise.
The gather form has the same physics; its use is as an independent check and to get speed and direction at the gates.
GTNEUT-type methods are not suitable: no neutral-neutral collisions and a poor free-molecular limit.

How sure:
- High: the method is valid for linearized BGK with diffuse walls in 2D, in our Kn range.
- High: plain iteration becomes too slow towards the low end; the cause is known and published.
- Medium: one direct or Krylov solve avoids this. Supported by radiation practice and by my 1D estimate, not by a 2D gas paper.
- Low: strong density variation, pump, hot inflow. No publication found.

What would change my mind:
- VVS08 showing that IMM is not cheaper than a discrete velocity method in 2D.
- A test in our geometry where the outer iteration on density does not converge, or where conservation is worse than ~0.1%.
- A need for gap Kn well below 0.1, or many species: then a velocity-grid method with GSIS scales better.

**For the GSIS path**: arXiv 2409.05895 computes a sub-divertor of DTT with pump, walls at about 300 K and Kn 0.04-4.3, in
88 steps and 44 core-hours, against 0.688 million core-hours for the DSMC it compares with (its Convergence section). That is 3D, with finite volumes
instead of characteristics, and it is much closer to our case than any paper in this report. 44 core-hours is
more than the ~26 of the 2D EIRENE run in the brief, but 3D and 2D cannot be compared directly.
