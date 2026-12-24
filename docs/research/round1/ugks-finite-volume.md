# Finite volume discrete velocity methods, UGKS, DUGKS, UGKWP (round 1)

Labels: no label = read in the paper's LaTeX source. "Abstract only", "search snippet", "from memory" = not read.
"I conclude" = my inference. "Own estimate" = my small script or scaling.
Names: DVM = discrete velocity method. CIS = conventional iteration (collision gain from the previous iteration).
IUGKS = implicit UGKS. Mean free path = mfp. Kn definitions differ slightly between papers.

**Short answer.** For Kn 30 to 0.1 the special UGKS/DUGKS flux is not needed: cells can be about one mfp, and a plain implicit
finite volume DVM is cheaper there. UGKS pays off towards the continuum (Kn about 0.01 and lower). The weak point of the whole
family for this case is high Kn: a finite set of velocities gives ray effects, where the view factor model is exact.

## 1. The method

**Plain words.** The gas is described by f, the number of particles per position and velocity. Choose a fixed set of velocities
(some hundreds to thousands) and a mesh. For each velocity, gas moves from cell to cell and collisions pull f towards a Maxwellian.
In a simple DVM, streaming and collisions are treated separately, so a cell must be smaller than the mfp. UGKS and DUGKS
include the collisions on the way to the cell face in the flux, so larger cells still give the right viscous flow.

**Equation.** BGK or Shakhov model: u . grad f = (g - f)/tau, tau = viscosity/pressure for BGK. In 2D the third velocity is
integrated out, leaving two functions (one for mass and momentum, one for the energy in the third direction).

**UGKS face value** (Xu et al. 2105.00392, Sec. 2.2, integral solution):
f_face(t) = (1/tau) int_0^t g(x',t') exp(-(t-t')/tau) dt' + exp(-t/tau) f0(x_face - u t).
Weight set by dt/tau: small gives free flight, large gives the Navier-Stokes flux. The same fluxes update f and the density,
momentum and energy of the cell, so it is conservative.

**DUGKS face value** (Wang et al. 1612.06590, Secs. 2.3-2.4): trapezoidal rule along the path over half a step s = dt/2:
phi_face = (2tau-s)/(2tau+s) phi(x_f - xi s) + s/(2tau+s) [phi_S(x_f - xi s) + phi_S(x_f)]. Simpler than UGKS, same idea.

**Implicit UGKS** (Zhu et al. 1704.03151 Sec. II.A; Xu et al. 2105.00392 Sec. 3). Each iteration: (a) predict the macroscopic
fields with a simplified implicit fluid operator, driven by the real kinetic flux residual; (b) solve one linear upwind system
per velocity with the predicted g. The flux keeps a physical time step (CFL below 1), so the steady answer depends on the cell size
but not on the approximate operator.

**How large may the cells be?** Liu et al. 2005.12613 (theorem, Sec. 3): Navier-Stokes is recovered if dx and dt stay below
order sqrt(Kn), instead of order Kn. Su et al. 2003.09958: DUGKS needs dx ~ sqrt(Kn), GSIS dx ~ 1; both still need dx ~ Kn in the
Knudsen layers at the walls. So "cells larger than the mfp" holds in the bulk, not where the wall layer matters.

**Relation to GSIS.** Both solve a kinetic step and a macroscopic step in turn.
- UGKS: collisions are inside the face flux; the macroscopic step is a helper that mostly speeds up convergence.
- GSIS: simple kinetic flux; the macroscopic equations contain the Newton and Fourier laws explicitly, plus corrections from f.
- Review 2609.24183: GSIS removes the mfp restriction "without requiring the time-dependent multiscale interface flux used in
  UGKS-type methods" and is not tied to one collision model.

## 2. The 11 questions

**1. Equation.** BGK, Shakhov (Prandtl number right) or ellipsoidal BGK, for all particles including walls. The two-step IUGKS paper
also includes the full Boltzmann operator (2105.00392). BGK, as in EIRENE, is the simplest case.

**2. Kn range and geometries.** Practically everything: cavity from Kn 10 to Re 1000 (1704.03151, 2105.00392, 1709.01819); flat plate,
cylinders, square cylinder; two cavities joined by a channel at Kn 0.001/10 on unstructured mesh (1503.07374); periodic square
cylinders at Kn 0.1 to 1e-4 (2005.12613). Closest to our case is a DTT divertor in D2, but with GSIS on a finite volume DVM,
not UGKS (Li et al. 2409.05895; Kn 0.0043-4.3).

**3. Error, against what.** Mostly line plots against DSMC, Ghia (continuum) or the fast spectral Boltzmann solver.
- 1612.06590: slip to free-molecular channel mass flow agrees with the reference. At Kn 1e-3, DVM with 20 cells is 16 % low in
  centre velocity, DUGKS with 10 cells 2 %. Coarse 32x32 cavity at Kn 10: peak heat flux 38 % off (DVM) against 11 % (DUGKS).
- 2612.24335 (cavity wall shear, Kn 1): 0.32 % too high with a 50x50 velocity grid; the error falls with the velocity step squared.
- I found no test of a gate or pump fraction at the 0.1 % level that we need.

**4. Cost and iterations as Kn drops.**

Same 64x64 cavity, CPU minutes (1612.06590, Table 2):
| Kn | 6.5e-4 | 0.026 | 0.1 | 1 | 10 |
|---|---|---|---|---|---|
| DUGKS, explicit | 6.06 | 2.35 | 41.5 | 273 | 503 |
| plain DVM, implicit | 11.9 | 0.20 | 0.35 | 1.2 | 4.0 |

With each method on the mesh it needs (Table 3) DUGKS is still 18, 30 and 15 times slower at Kn 0.1, 1, 10; it wins only
at 6.5e-4. This compares explicit with implicit, so most of the gap is the iteration, not the flux (per step DUGKS costs about 2x).

Implicit UGKS, cavity, steps / minutes (2105.00392, Table 1):
| Case | IUGKS | two-step | two-step + multigrid |
|---|---|---|---|
| Kn 10 | 80 / 13.8 | 80 / 13.8 | 33 / 7.7 |
| Kn 1 | 79 / 7.7 | 77 / 7.6 | 33 / 4.4 |
| Kn 0.075 | 169 / 3.6 | 51 / 1.2 | 20 / 0.6 |
| Re 100 | 923 / 19.5 | 74 / 1.7 | 36 / 1.1 |
| Re 1000 | 3480 / 73.5 | 263 / 6.0 | 187 / 5.6 |

The velocity grids differ per row, so compare minutes only within a row. For comparison, GSIS and CIS (Su et al. 1906.05280, cavity
table): delta 1 / 10 / 100 (Kn about 0.9 / 0.09 / 0.009): GSIS 16 / 31 / 36 iterations, CIS 14 / 99 / 1823.
Implicit DUGKS (1709.01819): 190 iterations at Kn 1 and 230 at Kn 0.075, 27x faster than explicit.
I conclude: plain iteration needs roughly 100 iterations at our lowest Kn, so acceleration is welcome but not essential.

**5. Mesh and velocity grid.**
- Gas mesh: published cavities use about 60x60 cells. Our 0.6 m with 3-4 mm cells is at most about 4e4 cells (less without the solid
  parts). So cells of one mfp are affordable in all our cases; near walls finer cells are needed at Kn 0.1.
- Velocity grid (2D), as used in papers: about 100x100 uniform at Kn 10 and 1, 28x28 half-range Gauss-Hermite at Kn 0.1 (1612.06590,
  1503.07374); 1192 unstructured points for all Kn (1905.06629, 1907.07109). So the grid is largest at high Kn.
- Ray effects (Zhu, Zhong, Xu 1909.01535, from the UGKS group): caused by the finite set of directions, worst without collisions, decays as
  exp(-t/tau) and is hardly visible after about 4 tau. The collisionless cavity with 60x60 velocities shows clear wiggles.
  Needed: velocity step <= dx/t. More angles, polar grids and refinement near zero speed help; Cartesian alignment hurts.
- 1907.07109: at Kn 10, 101x101 Cartesian points still show ray effects, 1192 well-placed points none visible (2319 against 189 s).
- 2608.00514: a collisionless cavity needed 241x241 velocities as reference.
- Own estimate (script `/tmp/claude-2538070/s/451458567282/scratchpad/ray.py`; exact free flight in a 2D slit, diffuse isothermal walls, height H, length L; only the velocity grid is discrete):

| Error in transmitted fraction | L/H 1 | L/H 5 | L/H 10 |
|---|---|---|---|
| 28x28 uniform | -1.2 % | -4.6 % | -10.7 % |
| 60x60 uniform | -0.27 % | -1.0 % | -2.6 % |
| 100x100 uniform | -0.10 % | -0.37 % | -0.92 % |
| 28x28 full-range Gauss-Hermite | -2.6 % | -9.6 % | -18 % |
| 60 equal angles | -0.11 % | -0.27 % | -0.72 % |
| 120 equal angles | -0.01 % | -0.07 % | -0.17 % |
| 400 equal angles | 0.00 % | 0.00 % | -0.01 % |

  Reference: 20000 angles (0.68438, 0.35641, 0.24056). Equal angles at one speed suffice only because this test is isothermal and
  collisionless; collisions need several speeds as well. The spatial error of a finite volume scheme comes on top.
- Why this matters: in the brief, collisions at Kn 10 change the pumped fraction from 0.3604 to 0.3643, about 1 %. I conclude a
  60x60 or even 100x100 Cartesian grid can make an error as large as the effect we want, at least in long narrow gaps. Use angle-based grids, or treat the
  direct flight from the walls separately (section 5).

**6. Partly absorbing walls, pumps, open boundaries.** Possible, little tested with UGKS/DUGKS.
- Li et al. 2409.05895 (GSIS on finite volume DVM): pump = (1-zeta) times diffuse re-emission, zeta 0.05-0.3, D2 inflow Maxwellian at the
  gaps, walls 300 K. This is our type of boundary; it carries over directly to any DVM (I conclude).
- Qin et al. 2611.04622 (DUGKS): walls with absorption probability 0 to 1; for full absorption the measured value was 1.0088.
- Inlet and outlet conditions for UGKS in microchannels: Hou et al. 2018 (search snippet).
- I found nobody who tested UGKS or DUGKS on a pump in a complex 2D geometry.

**7. Several species.** Yes in the literature, none of it read: DUGKS with the Andries-Aoki-Perthame model (Zhang et al. 2018), implicit DUGKS for
steady binary mixtures, claimed 1-2 orders faster than explicit (Zhang et al. 2025), UGKWP mixtures (2605.22274, 2009.06261); all abstract or snippet
only. One set of distributions per species, so cost grows at least linearly with their number.

**8. Noise.** None for DVM, UGKS, DUGKS. UGKWP has particle noise. Its authors: at low speed "the deterministic method with
acceleration techniques would still be a better choice" (1903.11861, cavity section).

**9. Open code.**
- dugksFoam (github.com/zhulianhua/dugksFoam, MIT): OpenFOAM 2.4 to 6, Shakhov, 1D/2D/3D, any unstructured mesh, MPI. Time stepping is
  explicit judging from file names (not read further). Boundary types include Maxwell wall and pressure in/out; none is named for absorption.
- Kinetic.jl (github.com/vavrines/Kinetic.jl, MIT): general toolbox; its README mentions no implicit steady solver.
- JAX_Kinetic_Solver (2612.24335): explicit 1D/2D UGKS, differentiable. Its separate 1D divertor example neglects neutral-neutral collisions.
- I found no open implicit or multigrid UGKS.

**10. What goes wrong according to authors and critics.** See section 3.

**11. Fit with the requirements of section 4** (I conclude, except where a paper is named).
| Requirement | Fit |
|---|---|
| 1. Gates both ways | Yes: f is known per velocity at each boundary face; also gives speed and direction of what returns |
| 2. Conservation | Yes by construction, if the discrete Maxwellian is corrected. Sampling it directly loses up to 3.8 % on a coarse grid (2612.24335) |
| 3. Several species | Possible, see question 7 |
| 4. Smooth response | Yes, deterministic; slope limiters could add small kinks |
| 5. Restart | Yes |
| 6. Equal to view factors without collisions | **No, only approximately**: velocity grid error plus numerical diffusion of the mesh |

## 3. Limits and criticism
- **Coarse cells are not automatically right.** Liu et al. 2005.12613, Sec. 4.4 (hot beam in a cavity, Kn 5e-3): UGKS with cells of 4 mfp agrees with
  R26 and GSIS, but refined to 0.1 mfp its velocity is "half the R26 and GSIS results, and further verification is needed". Unresolved in
  that paper. It is a weak flow driven by temperature, so unlike ours, but it warns against trusting agreement on one mesh.
- **False slip at walls.** Xin et al. 2501.05282: the usual discrete diffuse wall condition gives a false slip and temperature jump
  proportional to the time step (so to the cell size) in DUGKS; also in UGKS unless the wall cell is finer than the Knudsen layer.
  They give a corrected condition. With mfp-sized cells at Kn 0.1 this has to be checked.
- **Ray effects** at high Kn in complex geometry (question 5). 1909.01535 calls particle methods more appropriate in rarefied regimes.
- **Memory** for the velocity points is the main burden (review 2609.24183). In our 2D case it is small (section 5).
- **"UGKS needs thousands of iterations"** (1906.05280, GSIS group) is right for the 2016 version (923-3480 steps above), no longer for the
  2021 two-step multigrid version (36-187).
- **Direct UGKS-GSIS comparison:** no independent one, same case and same machine, found. What exists comes from the two groups:
  - Long et al. 2407.15541 (UGKS side; space station, Mach 25, Kn 0.01): 3798 core-hours against 7990 published for GSIS. But only
    1.53 % of the domain used discrete velocities, and GSIS solved more physics (about double the cost). I conclude: equal.
  - 2409.05895, introduction (GSIS side): GSIS is faster at equal cells and velocities. Claimed, no timing given there.
- **Model equation:** against the full Boltzmann equation velocities agree, heat flux deviates (1612.06590, Shakhov). For the
  user's BGK hypothesis this supports flow and pressure, not heat flux; hot inflow was not tested there.
- Multigrid was shown on structured meshes only (1704.03151); for unstructured meshes it is mentioned, not done.

## 4. Published cases to check a code against
| Case | Source | Numbers |
|---|---|---|
| Cavity wall shear, Kn 1 | 2612.24335, table | 21^2 cells: 0.048316, 0.048255, 0.048201 with 50^2, 64^2, 100^2 velocities, 0.048163 extrapolated; 41^2 cells, 50^2 velocities: 0.048389 |
| Poiseuille Kn 0.001-10, cavity Kn 6.5e-4 to 10 | 1612.06590, figures and Tables 1-3 | mass flow, profiles, CPU times |
| Cavity Kn 10, 1, 0.075, Re 100, 1000 | 2105.00392 Table 1; 1704.03151; 1905.06629 Table 1 | steps, times, profiles against DSMC |
| Flat plate, Mach 0.2 | 1704.03151, Tables II-III | iterations, drag against DSMC and the information preservation method |
| Two cavities joined by a channel | 1503.07374 | Kn 0.001 and 10, unstructured mesh |
| Fully and partly absorbing wall | 2611.04622, table | measured absorption, 1.0088 for 1 |
| DTT divertor, D2, 300 K, pump 0.05-0.3 | 2409.05895, Table 1 and figures | 92-98 iterations; 3D; pressure maps, pumped flux |

The slit transmissions of question 5 can test the collisionless limit (own numbers, not published ones).

## 5. What implementation on top of the 2D view factor model takes
Recommended form if this path is taken (I conclude): **plain implicit finite volume DVM with BGK, no UGKS flux**.
1. A gas mesh (triangles) of the sub-divertor, fitted to the existing wall segments. New: the view factor model needs none.
2. Velocity grid by angle and speed (for example 60-120 angles, 10-20 speeds); sizes to be tested, not taken from a paper.
3. Second-order upwind sweep per velocity, cell by cell in flight direction; walls, gate (0.5) and pump (0.3) as in 2409.05895.
4. Iterate the Maxwellian to convergence; discrete Maxwellian corrected for conservation.
5. If lower Kn is wanted later: add an accelerating macroscopic step. GSIS adds this to the same kinetic step; UGKS changes the flux.

**Size and time (own estimate).** 1e4-4e4 cells x about 1200 velocities x 2 functions = 2.4e7-1e8 numbers, 0.2-0.8 GB. The published cavity
with 3721 cells and 1192 velocities took 75-114 s on one core (1905.06629, Table 1). Scaled by cell count: about 4-20 minutes, against
about 26 core-hours for the low-noise EIRENE runs without collisions. The accuracy of the two is not shown to be equal, and our own code will not be as fast at first.

**Requirement 6.** An existing remedy for ray effects is to split f: the part that has not yet collided is computed exactly, only the collided part on the
velocity grid. It is known from neutron and radiation transport ("first collision source"; mentioned in 2408.05691 and 2609.24183),
and 1909.01535 describes the same split for wall emission in radiation. View factors with attenuation could supply the
uncollided part, so without collisions the present model would come back exactly. I found nobody who tested this split for a steady
isothermal gas with pumps. It needs its own literature search before anyone counts on it.

## 6. Papers

**Read properly (method, tables, conclusions):** Wang et al. 1612.06590 (DUGKS against DVM); Zhu et al. 1704.03151 (multigrid IUGKS); Xu et al. 2105.00392
(two-step IUGKS); Zhu, Zhong, Xu 1909.01535 (ray effects); Li et al. 2409.05895 (DTT divertor).

**Read in part (the sections cited):** 1503.07374, 1709.01819, 1903.11861, 1905.06629, 1906.05280, 1907.07109, 2003.09958, 2005.12613, 2407.15541, 2408.05691,
2501.05282, 2608.00514, 2609.24183, 2611.04622, 2612.24335. Many of these are preprints; I did not check which were peer reviewed.

**Wanted from the user** (in order of use; DOIs marked m are from memory):
| Paper | DOI | Why |
|---|---|---|
| Zhang, Zhang, Song, Guo, implicit DUGKS for steady binary mixtures, Commun. Comput. Phys. 2025 | not found | species, steady |
| Hou et al., inlet/outlet boundary conditions for UGKS, Commun. Comput. Phys. 23(5), 2018 | not found | gates, pumps |
| Zhu, Chen, Guo, dugksFoam, Comput. Phys. Commun. 213 (2017) 155-164 | PII S0010465516303642 | code details, scaling |
| Zhu, Zhong, Xu, Implicit UGKS for steady state solutions, J. Comput. Phys. 315 (2016) 16-38 | 10.1016/j.jcp.2016.03.038 (m) | original implicit version |
| Guo, Xu, Wang, DUGKS: low-speed isothermal case, Phys. Rev. E 88 (2013) 033305 | 10.1103/PhysRevE.88.033305 | original, isothermal |
| Xu, Huang, A unified gas-kinetic scheme, J. Comput. Phys. 229 (2010) | 10.1016/j.jcp.2010.06.032 (m) | original UGKS |

## 7. Conclusion for this case
- **UGKS/DUGKS: not the first choice for Kn 30 to 0.1.** Their advantage, cells much larger than the mfp, is not needed here, and
  explicit versions are 15-30 times slower than plain implicit DVM in this range. Sure: fairly (about 85 %).
- **Plain implicit finite volume DVM: a workable, noise-free candidate,** with about 10-100 iterations and gate and pump boundaries already shown on
  a divertor. It is also the kinetic step of finite volume GSIS, so the work is not lost if Kn goes lower. Sure: about 75 %.
- **Main doubt: Kn 3 to 30.** There the effect of collisions is about 1 %, similar to the velocity grid error of common grids, and
  requirement 6 is not met exactly. Methods that follow exact paths from the walls have the advantage there.
- **Towards the continuum:** the best UGKS and GSIS converge about equally fast. GSIS has the simpler flux and a free choice of kinetic step, which
  suits a view factor model better.
- **UGKWP: drop it** for this case (noise at low speed, as its own authors say).

**What would change my mind:** a need for Kn 0.01 or lower with a coarse mesh (UGKS becomes attractive); a test showing that 0.1 % in the pumped fraction is
reached with about 1000 velocities (requirement 6 is then met in practice); an open implicit UGKS code on unstructured mesh.

**Still open:** accuracy of a finite volume DVM for gate and pump fractions; the factor 2 conflict of 2005.12613; false wall slip at Kn 0.1 with
mfp-sized cells; whether the uncollided/collided split has been validated for rarefied gas flow.
