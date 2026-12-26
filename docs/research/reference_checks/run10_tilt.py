"""How D and D2 move just below the gates of run10 in EIRENE: net flux along the gate over net flux down, from density and momentum per triangle in fort.46 (last iteration: no error bar).
Second number: flux along the gate summed over the first 3 cm, nuclei, per nucleus that comes in [m] (torus); D2 goes up more than down, so for D2 only this one means something.
Along: from the first to the last point of surface 104 / 105 turned to point outwards (to larger R) at both gates. Idea and first numbers: the second review.
Usage: python3 run10_tilt.py <case> ...   (matplotlib/3.10.9-gfbf-2026.1 SciPy-bundle/2026.05-gfbf-2026.1); reads only"""
import json, os, sys
import numpy as np
cases = [os.path.abspath(c) for c in sys.argv[1:]]; os.chdir(os.path.dirname(os.path.abspath(__file__))); sys.argv = sys.argv[:1]
exec(open("noise.py").read().split('K=["30"')[0]); rng = np.random.default_rng(1).dirichlet([1, 1, 1], 400)
for c in cases:
    d = c + "/b2mn.exe.dir/"; g = read_triangle_mesh_us(d + "fort.33", d + "fort.34", d + "fort.35"); tria = TriangleGrid(g.nodes, g.cells, g.plasma_cell); f = read_eirene_data_fields(d + "fort.46"); y = tria.nodes[tria.cells]
    A = .5 * abs((y[:, 1, 0] - y[:, 0, 0]) * (y[:, 2, 1] - y[:, 0, 1]) - (y[:, 1, 1] - y[:, 0, 1]) * (y[:, 2, 0] - y[:, 0, 0])) * y[:, :, 0].mean(1) * 2 * np.pi
    S = {s["ILIM"]: np.array([s["P1"][:2], s["P2"][:2]]) / 100 for s in json.load(open(c + "/eirene_add_surfaces.input.json"))["ADDITIONAL_SURFACES"]["SURFACES"]}
    for name, z in (("D", neutrals(f, tria, "a", 2)), ("D2", neutrals(f, tria, "m", 4))):
        into = json.load(open("/scratch/leuven/380/vsc38070/claude_keep/atoms/run10/%s.json" % os.path.basename(c))); into = sum(into["down_D"]) + 2 * sum(into["down_D2"]); J = np.nan_to_num(z.n[:, None] * np.nan_to_num(np.column_stack([z.vr, z.vz]))); row = []
        for i in (104, 105):
            a, b = S[i] if S[i][1, 0] > S[i][0, 0] else S[i][::-1]; e = b - a; L = np.hypot(*e); e /= L; n = np.array([e[1], -e[0]]); near = np.flatnonzero(np.hypot(*(y.mean(1) - (a + b) / 2).T) < .4); P = np.einsum("pk,ckx->cpx", rng, y[near]) - a
            for lo, hi in ((0, .03), (.03, .08), (.08, .15)):
                w = ((P @ e > 0) & (P @ e < L) & (P @ n > lo) & (P @ n < hi)).mean(1) * A[near]; F = w @ J[near] / w.sum(); row.append("%+.2f" % (F @ e / (F @ n)) + (" [%+.4f m]" % (F @ e * w.sum() * (1 if name == "D" else 2) / into) if lo == 0 else ""))
        print("%-18s %-2s along / down at 0-3, 3-8, 8-15 cm:  gate 1  %s   gate 2  %s" % (os.path.basename(c), name, "  ".join(row[:3]), "  ".join(row[3:])))
