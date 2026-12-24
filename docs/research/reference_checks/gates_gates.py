exec(open("noise.py").read().split('K=["30"')[0])
import numpy as np
def seg_hit(a,b,c,d):
    x=lambda p,q,r:(q[...,0]-p[...,0])*(r[...,1]-p[...,1])-(q[...,1]-p[...,1])*(r[...,0]-p[...,0])
    return (x(a,b,c)*x(a,b,d)<0)&(x(c,d,a)*x(c,d,b)<0)
out={}
for name in ("shielded_kn10_nocoll","shielded_kn10_coll_gates"):
    d=R+name+"/"; f46=read_eirene_data_fields(d+"fort.46"); m=read_triangle_mesh_us(d+"fort.33",d+"fort.34",d+"fort.35"); tria=TriangleGrid(m.nodes,m.cells,m.plasma_cell)
    p=subdivertor_fluxes(read_eirene_data_fields(d+"fort.44"),seg,st); path=Path(p.p0); inn=subdivertor_triangles(tria,path)[1]
    d2=neutrals(f46,tria,"m",4); T=d2.t*11604.518; c=tria.nodes[tria.cells]; cen=c.mean(1)
    print("==",name)
    for g in ("gate1","gate2"):
        a,b=p.p0[p.segment==g][0],p.p1[p.segment==g][0]
        cut=np.zeros(len(c),bool)
        for i,j in((0,1),(1,2),(2,0)): cut|=seg_hit(c[:,i],c[:,j],np.broadcast_to(a,c[:,i].shape),np.broadcast_to(b,c[:,i].shape))
        node=np.isin(np.arange(len(m.nodes)),np.unique(tria.cells[cut])); nb=node[tria.cells].any(1)&~cut
        inside=np.zeros(len(c),bool); inside[inn]=True
        far=~inside&~cut&(np.hypot(*(cen-(a+b)/2).T)<.12)
        for nm,s in(("cut by gate",cut),("next to it, inside",nb&inside),("divertor side",far)):
            print("%s %-19s %4d cells  n %.2e  T density-weighted %5.0f K  (range %.0f-%.0f)"%(g,nm,s.sum(),np.nanmean(d2.n[s]),np.nansum(d2.n[s]*T[s])/np.nansum(d2.n[s]),np.nanmin(T[s]),np.nanmax(T[s])))
