p = "/vsc-hard-mounts/leuven-data/380/vsc38070/reduced_model_subdivertor/.worktrees/collision-research/docs/research/2026-12-24-hot-molecules-collision-model.md"
s = open(p).read()
R = [("In the slab plain iteration needed at most 1.4 times as many rounds as Shakhov; GMRES in 2D is untested.", "In the slab plain iteration needed 1.0 to 2.6 times as many rounds as Shakhov; GMRES in 2D is untested."),
("density 1.1 %, pumped 0.3041: about half of the error is resolution, the rest is the model. Factor 4 is too coarse (7-11 %).", "density 1.1 % instead of 1.7 %, but pumped still 0.3041: most of the error in the pumped fraction is the model, not resolution. Factor 4 is too coarse (density 7-11 % at tau 5 and 20)."),
("15 times at 100 eV.** Its 0.3071 at 20 000 K is not \"real D2\".", "15 times at 100 eV.** At 20 000 K (about 3 eV) it is 1.6 times, so the 0.3071 there is somewhat too high for real D2."),
("Now: density passes everywhere; pumped fraction and energy only up to tau 3 with little hot gas. **So it does not pass yet for ITER-like density.**", "Now: density passes in all five; the pumped fraction fails in the last three (+0.006 to +0.010), the energy in the last two. **So it does not pass yet for ITER-like density.**"),
("Mesh and velocity grid (all but the energy groups), DSMC cells and step were refined at tau 5: under 0.3 % change.", "Mesh and velocity grid (all but the energy groups), DSMC cells and step were refined at tau 5: density changes under 0.3 %."),
("a head-on or average collision takes half of the energy", "an average collision takes half of the energy")]
for a, b in R:
    assert s.count(a) == 1, a
    s = s.replace(a, b)
open(p, "w").write(s); print(len(s.splitlines()))
