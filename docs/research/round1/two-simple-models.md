# Path 8: two simple models without a transitional one

Round 1, 2026-12-24. Free-molecular (FM) model stretched to lower Kn, fluid model stretched to higher Kn, error in between accepted.

Labels: **[P]** = read in the paper's text. **[A]** = abstract only. **[S]** = search snippet. **[C]** = my own calculation from published
tables. **[M]** = from memory. "I conclude" = my reasoning. Kn = lambda/a with a the gap height (tube: radius), and
delta = 0.886/Kn (Sharipov & Seleznev 1998, eq. 2.2, 2.3). With this definition Kn 0.1 is delta 8.9.

## 0. Short answer
- The gap between both models is **wide and the error in it is large**: Kn about 10 down to 0.1, which is almost the whole range of our
  cases. How large depends on the geometry and the quantity:

| Case | Worst error of the better of the two models | Where |
|---|---|---|
| Thin slit, flow rate, FM or Stokes [C] | about 50 % | Kn 0.3 |
| Channel length = 1 gap [C] | about 25 % (FM; the fluid estimate is no better) | Kn 0.9 |
| Channel length = 5-10 gaps [C] | 7-9 %, partly because errors cancel | Kn 1-2 |
| Channel length = 30 gaps [C] | about 30 % | Kn 2 |
| 2D lid-driven cavity, fluid with first-order slip (no FM data) [P, C] | 19 % at Kn 0.07, 46 % at Kn 0.35 (wall stress) | |
| **JT-60SA sub-divertor, FM model, Kn < 0.5 [P]** | **pressure 20-40 % off, temperature 3-46 % off** | whole domain |

- First-order collision corrections do not rescue the FM side. R13 moment equations do help the fluid side: under 10 % up to Kn 0.5-0.7
  in channels and a cavity. R13 is no longer a "simple" model.
- Useful by-products: free benchmark tables, a correct fluid boundary condition for partly absorbing walls, and a bridging formula that
  is good to 6 % for a slit and 1 % for a long tube, but only for flow rates of single elements.

## 1. The method
**FM side.** View factors, plus the first effect of collisions as an expansion around Kn = infinity. Methods: iterate the integral kinetic
equation once from the FM solution (Willis 1965 [S]), or use the fundamental solution of the linear Boltzmann equation (Wang & Yu 1971 [A]).
- The first correction is of order delta ln(delta), then delta (Wang & Yu [A]; Sharipov eq. 3.60 for a tube [P]). The logarithm means the
  correction appears early: a slit already flows 6-7 % more than FM at Kn 8.9 (Sharipov Table 26 [P]).

**Fluid side.** Stokes / Navier-Stokes with slip and jump:
- Slip: `u_wall = A1 lambda du/dn - A2 lambda^2 d2u/dn2` (Hadjiconstantinou 2005, eq. 4.2 [P]).
  - Hard spheres: A1 = 1.11, A2 = 0.61 [P]. For the flow rate use A2 = 0.31, because the Knudsen layer adds a part (eq. 4.3 [P]).
  - BGK: first-order slip coefficient s_P = 1.016; hard spheres 0.985 (Sharipov eq. 3.77, 3.79 [P]).
- Long channel: `G = delta/6 + s_P` (eq. 3.75 [P]). Thin slit: Stokes gives `G = 0.348 delta` (eq. 4.22 [P]).
- Short channel, no slip: `G = (delta/6) L/(L + 8/(3 pi))`, L in gap heights (eq. 5.18 [P]).

**R13 moment equations** (Theisen & Torrilhon 2020, linear, steady, 2D [P]): conservation laws plus equations for stress and heat flux
(their eq. set in section 2), closures `m = -2 Kn (grad sigma)`, `R = -(24/5) Kn (grad s)`, `Delta = -12 Kn (div s)`, and six wall
conditions. Third order in Kn (Rana et al. 2013 sec. 5.3 [P]). In 2D: p, u (2), sigma (3), theta, s (2) = 9 unknowns per point.

## 2. The 11 questions
**1. Which equation is solved?** Collisionless Boltzmann (view factors) on one side; Stokes/Navier-Stokes-Fourier with slip, or R13, on
the other. Nothing solves the kinetic equation in between.

**2. Tested Kn range and geometries?**
- FM corrections: slits, orifices, tubes, isolated bodies, for Kn well above 1. I found nobody who applied them to a complex 2D domain.
- Slip models: channels, tubes, cavity, porous media. R13: channel, cavity (Kn up to 0.7), cylinder, Knudsen pump.
- Real sub-divertors: collisionless against collisional DSMC for JT-60SA; a bridging-formula network (ITERVAC) against DSMC for ITER.

**3. Error, against what?** Four blocks.

*a) Long channel, flow rate against BGK (Sharipov Table 3) [C].* FM has no finite value for an infinite channel.

| Kn | 0.09 | 0.18 | 0.30 | 0.44 | 0.59 | 0.89 | 1.3 | 1.8 | 8.9 |
|---|---|---|---|---|---|---|---|---|---|
| no slip | -40 % | -58 % | -71 % | -79 % | -84 % | -89 % | -93 % | -95 % | -99 % |
| first-order slip | -3 % | -7 % | -11 % | -15 % | -19 % | -23 % | -27 % | -31 % | -49 % |
| second-order slip (1.11, 0.31) | -2 % | -4 % | -4 % | -2 % | 0 % | +6 % | +15 % | +27 % | +189 % |

- Against the Boltzmann equation (Ohwada, Sharipov Table 2) the second-order row is within 2 % up to Kn 0.45, +4 % at 0.68, +9 % at 0.9 [C].
  Agrees with "very good agreement up to Kn 0.4" (Hadjiconstantinou 2005 sec. 4.2 [P]).

*b) Thin slit and short channels, flow rate against BGK (Sharipov Tables 26 and 34) [C].*

| Kn | 8.9 | 3.5-4.4 | 1.8-2.2 | 0.89 | 0.44 | 0.22 | 0.09-0.11 |
|---|---|---|---|---|---|---|---|
| slit: FM | -6 % | -12 % | -20 % | -30 % | -44 % | -60 % | -74 % |
| slit: Stokes | -97 % | -92 % | -86 % | -76 % | -61 % | -44 % | -28 % |
| slit: FM + Stokes added | -3 % | -5 % | -6 % | -6 % | -6 % | -4 % | -2 % |
| length 1: FM | -5 % | -8 % | -14 % | -25 % | -36 % | -49 % | -61 % |
| length 5: FM | -1 % | -2 % | -3 % | -9 % | -16 % | -30 % | -47 % |
| length 5: fluid | -13 % | -12 % | -10 % | -8 % | -3 % | +1 % | +6 % |
| length 10: FM | +2 % | +5 % | +7 % | +6 % | -1 % | -16 % | -37 % |
| length 10: fluid | -28 % | -24 % | -21 % | -14 % | -8 % | -4 % | +2 % |
| length 30: FM | +17 % | +25 % | +32 % | +38 % | +31 % | +12 % | -15 % |
| length 30: fluid | -40 % | -35 % | -29 % | -20 % | -12 % | -7 % | -1 % |

- The "fluid" rows are my estimate: eq. 5.18 with first-order slip added. No paper gives them. For length 1 this estimate is 20-40 % too
  high everywhere, so it is not usable there.
- FM crosses the real curve in long channels (Knudsen minimum): a small error there is a coincidence, not accuracy.

*c) 2D recirculating flow: lid-driven cavity, against the integro-moment method (Rana et al. 2013, Tables 1 and 2 [P]; percentages [C]). Their Kn is 0.71/delta, so multiply by 1.25 to get ours.*

| Kn | wall stress: R13 / slip 1 / slip 2 | vortex flow: R13 / slip 1 / slip 2 |
|---|---|---|
| 0.071 | +3 / +19 / -4 % | -1 / -4 / -10 % |
| 0.141 | +1 / +31 / -11 % | -5 / -16 / -33 % |
| 0.354 | -4 / +46 / -37 % | -6 / -41 / -71 % |
| 0.707 | -9 / +54 / -60 % | see paper |

- **Second-order slip, excellent in a channel, is worse than first order here.** The authors: slip Navier-Stokes "cannot be expected to
  give reliable results above Kn = 0.05" (sec. 5.3 [P]).
- Porous 2D media: slip Navier-Stokes is correct only to first order in Kn. For discs at porosity 0.8 it is linear only to Kn 0.02, then
  saturates; even the third-order R20 equations drop below BGK from Kn 0.2 and do not converge at larger Kn (Wu et al. 2017 sec. 3.1 [P]).
- R13 profiles in Couette flow against DSMC: velocity 0.6 % off at Kn 0.1, 4-7 % at Kn 0.5; heat flux 1-7 %; normal stress 20-35 %
  (Hu, Yang & Cai 2020, table of mean relative deviations [P]).
- R13 in Poiseuille flow overpredicts the flow above Kn 0.4; 26 moments work to Kn 1 (Gu & Emerson 2009 [A]).

*d) Our own machine: JT-60SA sub-divertor, 2D, D2, DSMC with and without collisions (Gleason-Gonzalez, KIT thesis 2022, sec. 5.1.3 [P]).*
- Same length for Kn as ours: the 0.045 m gap. Gates at 1.2 and 4.4 Pa, gas entering at 1100-2000 K, walls 293 K, pump sticking 3 %.
- Kn is below 0.5 everywhere: "neither a free collisional nor a continuum approach" describes the flow well enough.
- Collisions raise the pressure by 20-40 % (30 % below the dome, 25 % in region II, 40 % in the pump region IV).
- Temperature differs by 3-46 %, most near the gates.
- An earlier abstract of the same group says more than a factor two for Kn 0.1 to 1 (Day et al., IAEA FEC 2016 [A]). I could not open the
  paper, so I do not know why it is larger.
- Differences with our cases: hot inflow and a weaker pump (3 % instead of 30 %), so the numbers do not carry over one to one.

**4. Cost and iterations as Kn drops?**
- Both limits are cheap: one linear solve each. Cost does not explode at low Kn; that is the attraction.
- R13 finite elements: 24,788 nodes solved in 4 s, 96,952 nodes in 20 s (direct solver, 64 vCPU, Theisen Table on the Knudsen pump [P]).
  R13 cavity, 75 x 75, nonlinear, plain Matlab: 15 min (Rana sec. 4 [P]).
- For comparison, a discrete velocity BGK solve in 2D: 68 s at Kn 0.1-1 on 801 x 401 points, 8 cores (Wu Table 1 [P]). **So at the Kn
  where the two simple models fail, the kinetic equation itself is not slow.** The slow part is Kn 0.001 (366,000 iterations).

**5. Mesh in the gas and velocity grid?** FM: none. Fluid and R13: a mesh in the gas, no velocity grid. R13 needs the Knudsen layer
resolved near walls and corners.

**6. Partly absorbing walls, pumps, open boundaries?**
- Partly absorbing wall for a fluid: known from kinetic theory for a wall that takes up a fraction sigma and emits the rest diffusely.
  Pressure jump `(p_w - p_0)/p_0 = eps_p(sigma) J/(n0 v0)` with eps_p = -2.132, -4.495, -7.449, -16.31 for sigma = 1, 0.6, 0.4, 0.2
  (arXiv 2406.00760, Table 2 [P]).
  - The table follows `2.132 + 2 sqrt(pi) (1 - sigma)/sigma` within 0.3 % [C]. For our gates (0.5) this gives 5.68, for the pump (0.3) 10.4.
  - Using the plain effusion flux as fluid boundary condition would underpredict the flux by 20 % (0.5) and 12 % (0.3) [C].
  - It is linear: valid for small net flux and a wall near equilibrium with the gas. A pump that only absorbs and never emits is outside
    it in principle. I found nobody who tested this for vacuum pumps.
- R13 open boundary: `eps chi ((p - p_w) + sigma_nn) = u_n - u_n,w` (Theisen, inflow condition in sec. 2 [P]). A numerical device with a free
  coefficient, no kinetic derivation. R13 conditions for evaporation with a sticking coefficient exist (Struchtrup et al. [S]).
- FM and DSMC take absorption directly (KIT thesis sec. 5.1 [P]).
- What returns through the gates by direction (requirement 1): a fluid gives only density, speed, temperature, stress and heat flux.

**7. Several species?** FM: trivial. Fluid: needs diffusion and extra slip coefficients. R13 for mixtures is cited as future work by Theisen
[P]. Not looked at further.

**8. Noise?** None on either side.

**9. Open code?** fenicsR13 (Python/FEniCS, public, on Zenodo [P]). Any Stokes finite element code for the slip model.

**10. What goes wrong according to authors and critics?** See section 3.

**11. Requirements of the brief.** 1 (gates by direction): FM yes, fluid no. 2 (conservation): fluid yes; the first FM iterate not
guaranteed (section 3). 3 species: later. 4 smooth: each model yes, but a switch between them gives a jump. 5 restart: not needed.
6 (equals view factors without collisions): FM yes, **fluid and R13 no**.

## 3. Limits and criticism
- **FM corrections for slits and orifices**: "there is no agreement between them", they work only at "very small values of the rarefaction
  parameter" and are "useless in practice" (Sharipov & Seleznev 1998 sec. 4.1 [P]). An example of the disagreement: Wang & Yu find a
  negative first correction for the isothermal slit [A], while the tabulated flow rises from the start (Table 26 [P]). Their case has a finite
  pressure ratio, the table a small one, so this is not a strict contradiction.
- **The first iterate can create mass.** For 2D bodies with diffuse walls it "is incapable of describing the correct physics" and has false
  sources and sinks as large as the effect itself (Hamel & Cooper 1973 [A]). It is about isolated bodies in an unbounded gas; whether it
  holds in a closed domain is open. Relevant for any path that stops after one collision iteration.
- Tube formula eq. 3.60 gave worse results than plain FM when I evaluated it (-13 % against +7 % at Kn 8.9) [C]. Its linear term does not match
  the paper's own Table 7, so there may be a misprint. I do not use it as evidence.
- **Slip in complex geometry**: "NSEs with FVBC are widely misused"; any non-linear Kn dependence from them is "highly questionable" (Wu
  2017 [P]). With accommodation 0.5 instead of 1, errors reach 160 % and more (sec. 4 [P]).
- **Two regimes in one domain.** Kn 10 in our 4.5 cm gap is Kn 0.75 over the 60 cm region; Kn 1 is 0.075 [C]. So no case from Kn 10 to 1 is
  purely FM or purely fluid. Gas in equilibrium with its walls is unaffected by collisions, so the error scales with the distance from
  equilibrium, not with Kn alone (I conclude).

**Hybrid (both models with an interface).**
- Usual switch: gradient-length Knudsen number above about 0.05 means kinetic (Boyd [S]). It marks where a fluid fails, so the other side has
  to be a *kinetic* solver. I found **no paper that couples a fluid directly to a free-molecular model** in one domain.
- Kinetic BGK + Navier-Stokes, plate channel between reservoirs, delta 10 (Kn 0.09), switch at 0.015 (Rovenskaya & Croce 2011 [P]): the
  hybrid flow rate was within 3 % of BGK for a slit, but **50 % off for length 5 and 70 % off for length 10** at pressure ratio 0.1. At 0.5
  the difference was 13 %, at 0.9 small. The hybrid followed the Navier-Stokes solution, also in the kinetic part, because of the
  Chapman-Enskog inflow at the interface. The authors call for more work; later papers (2013-2016) exist, not read.
- Plasma edge (Horsten et al. 2021, JET [P, abstract and introduction only]): fluid atoms in the plasma grid, kinetic atoms in the voids. The
  hybrid cuts the difference with full kinetic from about 150 % to 20-40 %. They treat the void, our region, kinetically.

**Bridging formulas over all Kn.**
- FM + Stokes simply added for a slit: at most 6 % low over all Kn [C]. Measurements on orifices give nearly the same: `G = 1 + 0.342 delta`
  (Borisov, Sharipov eq. 4.13 [P]).
- Beskok-Karniadakis for a long tube: within 1.1 % of BGK over Kn 0.02-90 [C]. I used the factor `1 + 4 Kn/(1 + Kn)` [M]; the version printed
  in Wu et al. (`1 + 4 Kn`) gives -60 % at high Kn and looks like a misprint.
- As a network for a real divertor: ITERVAC (4 fitted coefficients per duct) claims 5-20 % for tubes and 8-40 % for thin orifices in the
  transitional regime. Against DSMC in the ITER sub-divertor it agrees at 6 of 10 probes and is **off by a factor two or more at 4 of 10**
  (KIT thesis sec. 5.2, eq. 5.4 and Fig. 5.43 [P]).

## 4. Published test cases to check a code against (all open)
All from Sharipov & Seleznev 1998 unless noted. They serve every path, not only this one.
- Long channel, BGK: Table 3 (delta 0.01-10); Boltzmann, hard spheres: Table 2. Example: delta 1 gives 1.5389 (BGK).
- Thin slit, small pressure difference: Table 26. BGK, diffuse: 1.066, 1.438, 4.556 at delta 0.1, 1, 10.
- **Channel of finite length 1, 5, 10, 30: Table 34.** The closest to our gap. Example: length 5 gives 1.00, 1.10, 2.18 at delta 0, 1, 10.
- FM transmission of a channel: Table 29 (length 1: 0.6844; 5: 0.3565). Direct check of the current view factor model.
- Circular orifice: Pantazis & Valougeorgis 2011, Table 2 (1.04, 1.37, 4.35 at their delta 0.1, 1, 10).
- Lid-driven cavity: Rana et al. 2013, Tables 1 and 2 (stress and vortex flow, Kn 0.07-0.7).
- Partly absorbing wall: arXiv 2406.00760, Table 2.
- JT-60SA sub-divertor: KIT thesis, Table 5.3 (input) and Figs. 5.25-5.28 (figures only, no tables).

## 5. What it takes to build on the view factor model
- Slip-Stokes model: 2D mesh of the gas, a Stokes + heat solver with slip and jump, the sticking condition of question 6. The
  simplest of the three.
- R13: same mesh, start from fenicsR13, add the sticking condition for all moments. FEniCS (old version) on the cluster is a risk.
- Bridging: a transmission factor per opening. Little work, but it needs the domain cut into ducts, and gives flows, not fields.
- Interface FM-fluid inside the domain: no published recipe. This would be inventing a method, so not proposed.
- Better use: the fluid equations with these boundary conditions are the *macroscopic half* of GSIS (path 1/2). Work on them is not lost.

## 6. Papers
**Read (complete, or the sections cited above):**
- Sharipov & Seleznev, J. Phys. Chem. Ref. Data 27, 657 (1998), doi 10.1063/1.556019 (free at NIST)
- Rana, Torrilhon, Struchtrup, J. Comput. Phys. 236, 169 (2013) (author's site)
- Wu et al., J. Fluid Mech. (2017), arXiv 1704.03826
- Gleason-Gonzalez, PhD thesis KIT (2022), publikationen.bibliothek.kit.edu/1000152187, sec. 5.1.3 and 5.2
- Hadjiconstantinou & Al-Mohssen, J. Fluid Mech. 533, 47 (2005); Struchtrup & Torrilhon, Phys. Rev. E 78, 046301 (2008) + erratum
- Theisen & Torrilhon, arXiv 2007.05944; Hu, Yang & Cai, arXiv 2010.03434; Kalempa & Graur, arXiv 2406.00760 (jump coefficients)
- Pantazis & Valougeorgis and Rovenskaya & Croce, both 3rd Micro and Nano Flows Conf. (2011), Brunel repository

**Wanted from the user (paywall or site refuses the cluster), most useful first:**
1. Gleason-Gonzalez et al., "Simulation of collisional effects on divertor pumping in JT-60SA", EFCP150614, scipub.euro-fusion.org, and Day et
   al., preprint WPSACP16_15285 on the same site. Free, but the site does not answer from the cluster. Our geometry; explains the factor two.
2. Hamel & Cooper, "Nature of the first iterate for nearly-free molecular flow", Phys. Fluids 16 (1973), doi 10.1063/1.1694171. Does one
   collision iteration lose or create mass? Matters for paths 1 and 5 too.
3. Rovenskaya & Croce, "Application of hybrid solver to gas flow through a slit at arbitrary pressure ratio", Vacuum (2014),
   doi 10.1016/j.vacuum.2014.04.018. Did they repair the hybrid?
4. Gu & Emerson, J. Fluid Mech. 636, 177 (2009), doi 10.1017/S002211200900768X. 26 moments, up to Kn 1.
5. Wang & Yu, J. Fluid Mech. 50, 565 (1971), doi 10.1017/S0022112071002763. Slit correction with finite pressure ratio.

## 7. Conclusion for this case
**Accepting the gap is not good enough as the main model.** The cases Kn 10 to 0.1 lie almost entirely inside it. For the same machine and the
same 45 mm length, leaving out collisions costs 20-40 % in pressure at Kn below 0.5, and in a 2D cavity a fluid with
first-order slip has the wall stress 19-46 % wrong between Kn 0.07 and 0.35. Nothing in the literature closes the gap from the FM side, and FM-fluid coupling has not been published.
- Confidence: high that slip-Stokes and FM corrections fail between Kn 0.1 and 1; fairly high that the total error in our case is tens of
  percent; low on the exact number, because our inflow is at wall temperature and our pump absorbs ten times more than in the thesis.
- User's idea about BGK: supported for isothermal gas. BGK and Boltzmann flow rates agree within 2 % in the channel. For flows with heat
  transfer the same review recommends the Shakhov model, because BGK has the wrong Prandtl number (Sharipov sec. 3.4.1 and 6 [P]). So: fine
  for 300 K gas on 300 K walls, not automatically for hot divertor gas.
- What I would keep: (a) the benchmark tables, for every path; (b) FM alone for Kn above about 10 in the gap; (c) R13 as the only serious
  option of this path, 5-10 % up to Kn 0.5, if the kinetic paths turn out too slow; (d) the sticking boundary condition for GSIS.
- What would change my mind: a valid collisional reference for our own cases showing that FM stays within the wanted error down to Kn 1 (possible,
  since inflow and walls are both at 300 K), or a user who accepts about 30 % in pressure. **Cheapest next test: compare the current
  view factor model with the first valid EIRENE collision case.**
