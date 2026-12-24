# one transport solve in a frozen background; does the field reproduce itself?
import sys, time, numpy as np
T0=time.time()
def tick(t): pass
W="/data/leuven/380/vsc38070/reduced_model_subdivertor/.worktrees/collision-research"; sys.path.insert(0,W)
from radiosity.geometry import load_geometry
import collisions.moc as M
from radiosity.solver import panel_zeta
from scipy.sparse.linalg import LinearOperator, gmres
E=np.load("/tmp/claude-2538070/eirene.npz"); tri=E["tri"]; share=E["share"]
a,b,c3=tri[:,0],tri[:,1],tri[:,2]; cr=lambda u,v:u[...,0]*v[...,1]-u[...,1]*v[...,0]
geo=load_geometry(W+"/geometries/jt60sa_subdivertor.toml"); A={"gate1":.5,"gate2":.5}; Kn=float(sys.argv[1]); n0=9e19/float(sys.argv[1]); g={i:{"n":n0,"T":300.} for i in A}
f0=M.solve(geo,.01,g,rate=0,absorbance=A); tr=f0["tracks"]; tick('free'); s=M.solve(geo,.01,g,absorbance=A,tracks=tr,tol=1e-5)
tick('collisions'); w=np.empty(tr.K,int)
for i,p in enumerate(tr.nodes[tr.tri].mean(1)):
    q=np.stack([cr(b-a,p-a),cr(c3-b,p-b),cr(a-c3,p-c3)]); q=np.where(q.sum(0)>0,q,-q); w[i]=np.argmax(q.min(0)/q.sum(0))
N=len(tri); V=np.bincount(w,tr.area,N); good=share[w]>.998; P=s["panels"]; lab=P["label"]; K,B=tr.K,tr.B; v0=np.sqrt(2*M.K_B*300/M.M_D2)
c,qq=M.speed_quadrature(12); z=panel_zeta(P,.3,A); unit=2/np.pi*(qq*c).sum(); refl=(1-z)/unit; nin=np.where((lab=="gate1")|(lab=="gate2"),1.,0.); one=np.ones(B)
avg=lambda x:(np.bincount(w,tr.area*x,N)/np.maximum(V,1e-30))[w]
def run(n,ux,uy,T):
    # rate, u and T frozen; every collision gives its particle back: the source density is the density itself (unknown)
    n,ux,uy=n/n0,ux/v0,uy/v0; th=T/300-1+2/3*(ux**2+uy**2); tau=(M.RATE_EIRENE*n0/v0*n[tr.seg_cell]*tr.seg_len).astype(np.float32); sh=np.stack([np.ones(K),ux,uy,th],1)
    def F(m,e):
        m=np.where(np.abs(m)<1e-30,1e-30,m); return tr.sweep((sh*m[:,None]).copy(),e.copy(),one,tau,c,qq,full=True)
    def op(x): m,arr,_=F(x[:K],x[K:]); return np.concatenate([m[:,0],refl*arr])
    b0=op(np.concatenate([np.zeros(K),nin])); cnt=[0]
    x,info=gmres(LinearOperator((K+B,)*2,matvec=lambda x:x-op(x),dtype=float),b0,rtol=1e-6,restart=80,maxiter=1,callback=lambda _:cnt.__setitem__(0,cnt[0]+1),callback_type='pr_norm')
    m,arr,_=F(x[:K],x[K:]+nin); inf=(unit*nin*tr.length).sum(); o=z*arr*tr.length/inf; f=[float(o[lab==i].sum()) for i in("pump","gate1","gate2")]
    return f,m

ks=("pumped","gate1","gate2"); f0f=[float(f0["fractions"][i]) for i in ks]; ref={10:[391,-180,-211],2.5:[1644,-910,-734],1:[3522,-2082,-1540],.5:[5330,-2920,-2410]}[Kn]
print("Kn",Kn,"solver change x1e5",[round(1e5*(float(s["fractions"][i])-a)) for i,a in zip(ks,f0f)],"EIRENE",ref,flush=True)
own=lambda x:x
for name,P_ in (("own 10 mm cells",own),("EIRENE's cells",avg)):
    m=np.stack([f0["n"]/n0]+[f0["n"]/n0*f0["u"][:,i]/v0 for i in(0,1)]+[0*f0["n"]],1); F_=[] 
    if name=="own 10 mm cells": m=np.stack([s["n"]/n0]+[s["n"]/n0*s["u"][:,i]/v0 for i in(0,1)]+[s["n"]/n0*(s["T"]/300-1+2/3*(s["u"]**2).sum(1)/v0**2)],1)
    start=m if name!="own 10 mm cells" else None
    if start is not None: m=last
    for it in range(2 if start is None else 14):
        a_=[P_(m[:,i]) for i in range(4)]; n_,ux,uy=a_[0],a_[1]/a_[0],a_[2]/a_[0]; T_=300*(1+a_[3]/a_[0]-2/3*(ux**2+uy**2))
        f,m=run(n_*n0,ux*v0,uy*v0,T_); F_.append(round(1e5*(f[0]-f0f[0])))
    last=m; print(name,"pumped per iteration",F_,"| change x1e5",[round(1e5*(x-y)) for x,y in zip(f,f0f)],"[%.0f s]"%(time.time()-T0),flush=True)
