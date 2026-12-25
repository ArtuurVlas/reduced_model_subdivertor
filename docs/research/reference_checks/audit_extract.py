"""EIRENE cases -> /tmp/claude-2538070/audit/eirene_fields.npz: D2 fields per triangle, flux per surface, fractions per iteration (audit of 2026-12-24).
Fields and fluxes are those of the last iteration only. Modules: matplotlib/3.10.9-gfbf-2026.1 SciPy-bundle/2026.05-gfbf-2026.1"""
import os, re, sys
os.chdir(os.path.dirname(os.path.abspath(__file__)))
exec(open("noise.py").read().split('K=["30"')[0])
cases = ["shielded_kn%s_%s" % (k, s) for s in ("nocoll", "coll") for k in ("30", "10", "5", "2p5", "1", "0p5")] + ["shielded_kn0p1_nocoll", "shielded_kn2p5_coll_hotwall", "shielded_kn2p5_coll_hotgas"]
out = {}
for c in cases:
    d = R + c + "/"; f44 = read_eirene_data_fields(d + "fort.44"); f46 = read_eirene_data_fields(d + "fort.46")
    s = read_userfluxparm(d + "b2.neutrals.parameters"); inflow = {g: s[k - 1] / 2 for g, k in st.items()}
    m = read_triangle_mesh_us(d + "fort.33", d + "fort.34", d + "fort.35"); tria = TriangleGrid(m.nodes, m.cells, m.plasma_cell)
    p = subdivertor_fluxes(f44, seg, st); fr = subdivertor_fractions(p, inflow); path = Path(p.p0); tri = tria.nodes[tria.cells]
    if "tri" not in out:        # as in cells_extract.py: every triangle with gas, and the share of it inside the walls
        q = np.einsum("qk,ckx->cqx", np.random.default_rng(1).dirichlet((1, 1, 1), 2000), tri); share = np.zeros(len(tri))
        box = ((tri.max(1) > p.p0.min(0)) & (tri.min(1) < p.p0.max(0))).all(1); share[box] = path.contains_points(q[box].reshape(-1, 2)).reshape(-1, 2000).mean(1)
        use = share > 0.002; out["tri"], out["share"] = tri[use], share[use]
        out["p0"], out["p1"], out["segment"], out["length"] = p.p0, p.p1, np.array(p.segment, str), p.length
    d2 = neutrals(f46, tria, "m", 4)
    for k, v in (("n", d2.n), ("T", d2.t * 11604.518), ("ur", d2.vr), ("uz", d2.vz)): out[k + "_" + c] = np.asarray(v)[use]
    out["phi_" + c] = p.Phi; out["inflow_" + c] = [inflow["gate1"], inflow["gate2"]]; out["last_" + c] = [fr["pumped_fraction"], *fr["leaving_fraction"].values()]
    its = []
    for block in re.findall(r"NO\. SPECIES  PUMPED FLUX\n(.*?)PUMPED FLUX \(ATOMIC\) PER SPECIES", open(d + "run.log").read(), re.S):
        f = {int(a): float(b) for a, b in re.findall(r"^\s*(\d+)\s+D2\s+(\S+)", block, re.M)}
        if 104 in f: its.append([sum(v for k, v in f.items() if k < 100) / sum(f.values()), f[104] / sum(f.values()), f[105] / sum(f.values())])
    out["its_" + c] = np.array(its)
    print("%-28s inflow %.4g %.4g | last fort.44 %s balance %.5f | %d iterations, second half %s" % (c, *out["inflow_" + c], np.round(out["last_" + c], 5), fr["balance"], len(its), np.array(its)[len(its) // 2:].mean(0).round(5) if its else None), flush=True)
np.savez("/tmp/claude-2538070/audit/eirene_fields.npz", **out); print("triangles", use.sum(), "whole", (share > .998).sum())
