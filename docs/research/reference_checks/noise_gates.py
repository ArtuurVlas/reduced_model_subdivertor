import sys, os, numpy as np
B="/data/leuven/380/vsc38070/solps-iter/"; sys.path.insert(0,B); sys.dont_write_bytecode=True
from matplotlib.path import Path
from scripts.PythonPostProcessing.IO import *
from scripts.PythonPostProcessing.Calc import *
R=B+"runs/JT60SA_narrow_Donly/"
seg={"inner_wall":("wall",[*range(39,58)]),"pump":("pump",[*range(58,66)]),"outer_wall":("wall",[*range(66,74),*range(75,82)]),
     "gate1":("gate",[104]),"dome":("wall",[*range(89,103)]),"gate2":("gate",[105])}
st={"gate1":8,"gate2":9}
def load(name):
    d=R+name+"/"; f44=read_eirene_data_fields(d+"fort.44"); f46=read_eirene_data_fields(d+"fort.46")
    s=read_userfluxparm(d+"b2.neutrals.parameters"); inflow={g:s[k-1]/2 for g,k in st.items()}; tot=sum(inflow.values())
    m=read_triangle_mesh_us(d+"fort.33",d+"fort.34",d+"fort.35"); tria=TriangleGrid(m.nodes,m.cells,m.plasma_cell)
    p=subdivertor_fluxes(f44,seg,st); fr=subdivertor_fractions(p,inflow); ins=subdivertor_triangles(tria,Path(p.p0))[1]
    d2=neutrals(f46,tria,"m",4); c=tria.nodes[tria.cells[ins]]; a,b=c[:,1]-c[:,0],c[:,2]-c[:,0]
    area=.5*abs(a[:,0]*b[:,1]-a[:,1]*b[:,0])
    return dict(fr=fr,phi=p.Phi/tot,len=p.length,n=d2.n[ins]/tot,T=d2.t[ins]*11604.518,v=np.hypot(d2.vr,d2.vz)[ins],area=area,seg=p.segment,tot=tot,ntot=d2.n[ins])
K=["30","10","5","2p5","1","0p5","0p1"]
run={k:load("shielded_kn%s_nocoll"%k) for k in K}
print("nocoll: Kn  pumped  out1  out2  balance")
for k in K:
    f=run[k]["fr"]; print("%5s %.5f %.5f %.5f %.5f"%(k,f["pumped_fraction"],*f["leaving_fraction"].values(),f["balance"]))
ref={q:np.mean([run[k][q] for k in K],0) for q in("phi","n","T","v")}; w=run["30"]["area"]; L=run["30"]["len"]
rms=lambda e,w:np.sqrt(np.average(e**2,weights=w))
def dev(r,label):
    en,eT,ev=100*(r["n"]/ref["n"]-1),100*(r["T"]/ref["T"]-1),100*(r["v"]-ref["v"])/ref["v"].max()
    pn=r["n"]*r["T"]; pr=ref["n"]*ref["T"]; ep=100*(pn/pr-1); ef=100*(r["phi"]/ref["phi"]-1)
    print("%-10s rms%%: n %.3f p %.3f T %.3f speed %.3f flux %.3f | largest n %.2f p %.2f T %.2f speed %.2f flux %.2f"%(label,rms(en,w),rms(ep,w),rms(eT,w),rms(ev,w),rms(ef,L),*(e[abs(e).argmax()] for e in(en,ep,eT,ev,ef))))
for k in K: dev(run[k],"nocoll "+k)
c=load("shielded_kn10_coll_gates"); f=c["fr"]; print("coll 10: %.5f %.5f %.5f balance %.5f"%(f["pumped_fraction"],*f["leaving_fraction"].values(),f["balance"]))
dev(c,"coll 10"); print("speed max m/s",ref["v"].max(),"mean T",np.average(ref["T"],weights=w), "n mean/gate", np.average(c["ntot"],weights=w)/9e18)
print("======== where is it hot")
d=R+"shielded_kn10_coll_gates/"; f46=read_eirene_data_fields(d+"fort.46"); m=read_triangle_mesh_us(d+"fort.33",d+"fort.34",d+"fort.35"); tria=TriangleGrid(m.nodes,m.cells,m.plasma_cell)
p=subdivertor_fluxes(read_eirene_data_fields(d+"fort.44"),seg,st); ins=subdivertor_triangles(tria,Path(p.p0))[1]
cen=tria.nodes[tria.cells[ins]].mean(1); T=c["T"]
print("T coll: min %.0f mean %.0f median %.0f max %.0f"%(T.min(),np.average(T,weights=w),np.median(T),T.max()))
print("area share T<310: %.2f, 310-350: %.2f, >350: %.2f"%tuple(w[q].sum()/w.sum() for q in(T<310,(T>=310)&(T<350),T>=350)))
g1=(p.p0[p.segment=="gate1"][0]+p.p1[p.segment=="gate1"][0])/2; g2=(p.p0[p.segment=="gate2"][0]+p.p1[p.segment=="gate2"][0])/2; pu=p.p0[p.segment=="pump"].mean(0)
for nm,g in(("gate1",g1),("gate2",g2),("pump",pu)):
    r=np.hypot(*(cen-g).T); print(nm,g.round(3)," ".join("%.2f-%.2fm:%.0fK"%(a,b,np.average(T[(r>=a)&(r<b)],weights=w[(r>=a)&(r<b)])) for a,b in((0,.05),(.05,.1),(.1,.2),(.2,.3),(.3,.5)) if ((r>=a)&(r<b)).any()))
o=np.argsort(-T)[:8]; print("hottest",[(cen[i].round(3).tolist(),round(T[i]),"n/ref %.2f"%(c["n"][i]/ref["n"][i])) for i in o])
at=neutrals(f46,tria,"a",2); print("D atoms inside / D2:",np.nansum(at.n[ins]*w)/np.sum(c["ntot"]*w))
print("fields:",[k for k in f46][:60])
print("panel flux dev by segment %:",{s:round(100*(c["phi"][p.segment==s].sum()/ref["phi"][p.segment==s].sum()-1),2) for s in seg})
