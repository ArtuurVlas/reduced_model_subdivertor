# Research brief: extending the view factor model with collisions

Status: started 2026-12-24. The user agreed with the plan and wants Claude to run it on its own, with almost no questions: a
side project, to see what Claude can do; it does not have to succeed. Slurm jobs are still asked first.

## 1. Goal (user)
Extend the free-molecular view factor model of the sub-divertor to the transitional regime and towards the continuum,
as a replacement for EIRENE in the sub-divertor.
- **Faster than EIRENE.** This is the main goal.
- **Deterministic preferred** (not required): Monte Carlo noise is a problem for later optimization.
- **Able to couple to EIRENE**, which keeps its extensive physics (impurities, scattering, chemistry). Now only the
  sub-divertor; gas leaking back through the gates to the plasma must be possible later, so leave room for it.

The user's line of thought: view factors come from the method of characteristics -> the same method with collisions
covers the transitional regime -> at small mean free path the iterations grow massively -> GSIS (General Synthetic
Iterative Scheme) speeds them up through synthetic fluid equations -> towards the continuum its higher-order kinetic
corrections go to zero and plain fluid equations remain.

**How to judge (user, 2026-12-24):** no fixed target for error or speed. Three things count: is it fast, can it couple to
EIRENE, and ideally, is it deterministic. A slight error is fine if the method is much faster. Claude judges and explains.

## 2. How the research is done (user)
This is the most important part of the project: with the wrong method, a good implementation is worth nothing.
- Start from the existing literature. **Do not invent methods.**
- Get immersed in each method before judging it: how it works, its limits, its strengths. "Promising or not" is a
  conclusion at the end, not a starting point.

Agreed way of working:
1. Find the key papers: the original, the main improvements, other groups, critical work.
2. Read them in full, not the abstract: equations, assumptions, boundary conditions, test cases.
3. Follow the method step by step, well enough to explain it to the user and answer questions.
4. Collect the evidence: Kn range really tested, accuracy, iterations, cost, compared with what.
5. Look for the limits: where it fails, what the authors admit, what they leave out.
6. Only then judge it for this case: complex 2D geometry, partly absorbing gates, a pump, later coupling to EIRENE.

Rules for the reports:
- Every key claim has a source that was actually read, with equation or section number. Memory is marked as memory.
- Keep apart: "the paper shows", "we conclude", "nobody seems to have tested this". A gap is reported, not filled in.
- Own reasoning is welcome: back-of-the-envelope estimates and small scripts to confirm or reject a gut feeling. But it is
  never the only argument for or against a method; that has to rest on the literature too.
- Papers behind a paywall go on a list for the user (KU Leuven access). No method is judged from its abstract.

## 3. Organisation (user's idea)
- A central committee oversees the project; subgroups (one agent each is enough) study one path each, in parallel, and
  report back. One more agent looks for what was overlooked. A critic who worked on no path checks the reports.
- Weak paths are stopped early, to save tokens. The promising ones go to implementation, in parallel, and are compared
  with the EIRENE reference runs.
- Still open: the final list of paths, which papers to start from (does the user have some?), the git setup.

### Paths named by the user (2026-12-24)
1. GSIS with a discrete velocity method (DVM) and the method of characteristics as kinetic step. Couples naturally to the
   current view factor model.
2. GSIS with DVM and finite volumes. Many papers from the group at SUSTech (China).
3. Monte Carlo as kinetic step: EIRENE or DSMC. Question to answer: is EIRENE's BGK background valid in the transitional
   regime? DSMC does not have that assumption.
4. UGKS (unified gas kinetic scheme), and how it relates to GSIS and to other kinetic steps.
5. The "gather" method, similar to the method of characteristics. Find papers or validation. An old branch by Claude
   exists somewhere on GitHub; the user says not to trust it.
6. Claude's own earlier ideas: the scout may check slip/moment fluid models, precomputed response and other accelerators
   (Anderson, diffusion synthetic) as topics. Claude's opinions on them stay in claude-unproven-ideas.md, not for agents.
7. A scout, in parallel, for what was overlooked.
8. Two simple models without a transitional one: stretch the free-molecular model to lower Kn and a fluid model to higher Kn,
   accept the error in between, and check whether that error is acceptable.
9. Hierarchical matrices (user, 2026-12-24): make the dense matrices of path 1/5 cheaper. An add-on, like GSIS, not a model.
   - arXiv 2508.11564 (EPFL, GBS neutrals; read in full by the scout): 20 000 cells 396 s dense, 34 s compressed; 45 000 cells
     only possible compressed (92 s); compression changes the density by less than 0.25 %. No obstacles, no neutral collisions.
   - arXiv 2209.07632 (view factors on planetary surfaces; abstract and parts read): blocks compressed although parts of the
     surface hide each other; storage and product grow linearly, but assembly stays quadratic (SVD, not cross approximation).
   - arXiv 2306.05789 (radiative transfer in integral form with reflecting walls; abstract and parts read): cross
     approximation, about 97 % compression in one test without visible difference.
   - Open: shadow edges together with a collision rate that follows the density. That rate changes the matrix, so it has to
     be rebuilt at every outer step: cheap assembly counts most.

### Additions proposed by Claude (from memory, not confirmed by the user, no paper read yet)
- View factors with an absorbing/emitting gas in between: zonal method (radiation), collision probability method (neutrons),
  transmission/escape probability method (fusion neutrals, GTNEUT).
- What fusion groups already did for sub-divertor gas: DIVGAS (KIT), fluid and hybrid neutral models (KU Leuven).

### Gaps found on review (user agreed, 2026-12-24)
- **Two rounds.** Round 1: find the key papers and answer the questions below briefly. Claude decides which paths go on and writes down why.
  Round 2: read in full and follow step by step, only for those. A path is stopped in round 1 only for a reason found in the
  papers, not for a missing paper.
- **Same questions for every path**, so reports can be compared (no scoring): 1. Which equation is solved? 2. Tested Kn range
  and geometries? 3. Error, against what? 4. Cost and iterations as Kn drops? 5. Mesh in the gas and velocity grid needed?
  6. Partly absorbing walls, pumps, open boundaries shown? 7. Several species? 8. Noise? 9. Open code available?
  10. What do the authors or critics say goes wrong? 11. Fits the requirements of section 4?
- **Test cases other than EIRENE:** collect published tables (channel, slit, driven cavity) for a first check of any code.
- **Every agent writes to its own file in this folder while it works**, so a stopped session loses little.
- **Paper access:** arXiv works from the cluster; ScienceDirect, AIP and Cambridge refuse automated downloads. The user
  downloads those (KU Leuven access) into papers/ in this folder.

## 4. Requirements for every method (user agreed, 2026-12-24)
1. Gates work both ways: any inflow in; what returns is known by species, speed and direction.
2. Particles and energy are conserved.
3. More than one species possible later (D2 first).
4. Smooth response to changes in the inflow.
5. Can start from its previous solution.
6. With collisions off it equals the current view factor model.

## 5. Facts about the case (measured or read in the code)
- Reference cases: solps-iter/runs/JT60SA_narrow_Donly/shielded_kn*_coll (Kn 30 ... 0.1), D2, walls and gates 300 K, gate
  absorbance 0.5, pump capture 0.3. **Kn 10 is valid since 2026-12-24** (shielded_kn10_coll, job 63351148): T 298.5 K (298.0 K without collisions), energy per wall hit within 0.2 %, balance 1.0, only
  D2 - D2 collisions. Fractions averaged over iterations 11-51 (reference_checks/iteration_scatter.py), scatter of one
  iteration 0.0002-0.0003: pumped 0.3643 (0.3604 without collisions), gate 1 0.3413 (0.3431), gate 2 0.2944 (0.2965). The
  difference is collisions, not noise: the first iteration, still without collision partners, gives 0.3601; flat from the third.
  The other Kn have been submitted.
  Two earlier versions were wrong: hot divertor gas entering through cells cut by the gates (now strata 1-7 are off), and D2
  colliding with a cold virtual D atom gas (now removed from the physics file).
- Kn is based on the 45 mm gap and the gate density; the sub-divertor is about 0.6 m across. At Kn 0.1 the mean free path
  is 3-4 mm.
- EIRENE uses BGK collisions (Kotov rates), with the rate evaluated at no less than 0.1 eV. At 300 K this is about 1.4
  times the rate at the real temperature. Read in the source, not checked against output.
- BGK viscosity = kT/rate: EIRENE's rate at 300 K gives 1.29e-5 Pa s, close to the D2 value (about 1.26e-5, from memory).
  With the rate it really uses (0.1 eV) it is 9.2e-6. So to compare with EIRENE, use EIRENE's rate, not the real viscosity.
- User's hypothesis, to check in papers: with diffuse walls, BGK (Prandtl 1) matched to viscosity is good enough. Check it
  also for incoming gas hotter than the walls and for walls at different temperatures.
- The collision runs use 1e6 particles per gate per iteration, the runs without collisions 5e7. Expected noise per cell is then
  about 0.2 % in density and 0.5 % in speed (scaled from the runs below, not measured). For smooth maps: restart from the
  converged background with 50 times more particles and few iterations.
- EIRENE noise without collisions: about 0.03 % rms in n, p and wall flux, 0.07 % in speed, at about 26 core-hours a run.
  Compare speed at equal accuracy.
