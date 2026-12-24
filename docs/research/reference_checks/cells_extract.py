"""EIRENE's triangles inside the sub-divertor (corners, share inside the walls) -> /tmp/claude-2538070/eirene.npz, for cells_eirene.py.
Modules: matplotlib/3.10.9-gfbf-2026.1 SciPy-bundle/2026.05-gfbf-2026.1"""
import os; os.chdir(os.path.dirname(os.path.abspath(__file__)))
exec(open("noise.py").read().split('K=["30"')[0])
d=R+"shielded_kn10_coll/"; m=read_triangle_mesh_us(d+"fort.33",d+"fort.34",d+"fort.35"); tria=TriangleGrid(m.nodes,m.cells,m.plasma_cell)
p=subdivertor_fluxes(read_eirene_data_fields(d+"fort.44"),seg,st); path=Path(p.p0)
c=tria.nodes[tria.cells]
g=np.random.default_rng(1).dirichlet((1,1,1),400); pts=np.einsum("qk,ckx->cqx",g,c)
box=((c.max(1)>p.p0.min(0))&(c.min(1)<p.p0.max(0))).all(1); share=np.zeros(len(c))
share[box]=path.contains_points(pts[box].reshape(-1,2)).reshape(-1,400).mean(1)
use=share>0.002; np.savez("/tmp/claude-2538070/eirene.npz",tri=c[use],share=share[use]); print("cells",use.sum())
