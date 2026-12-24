# Monte Carlo of bgk_monte_carlo.c in (a) the solver's background, (b) EIRENE's own averaged fields, same mesh
import sys, ctypes, time, numpy as np
W="/data/leuven/380/vsc38070/reduced_model_subdivertor/.worktrees/collision-research"; sys.path.insert(0,W)
from radiosity.geometry import load_geometry
import collisions.moc as M
from radiosity.solver import panel_zeta
which=sys.argv[2:]; Kn=2.5; k="2p5_coll"; n=9e19/Kn; A={"gate1":.5,"gate2":.5}
geo=load_geometry(W+"/geometries/jt60sa_subdivertor.toml")
s=M.solve(geo,.01,{g:{"n":n,"T":300.} for g in A},absorbance=A,tol=1e-5); tr=s["tracks"]; P=s["panels"]
v0=np.sqrt(2*M.K_B*300/M.M_D2); K,B=tr.K,tr.B
E=np.load("/tmp/claude-2538070/eirene.npz"); t3=E["tri"]; a,b,c=t3[:,0],t3[:,1],t3[:,2]; cr=lambda u,v:u[...,0]*v[...,1]-u[...,1]*v[...,0]
w=np.empty(K,int)
for i,p in enumerate(tr.nodes[tr.tri].mean(1)):
    q=np.stack([cr(b-a,p-a),cr(c-b,p-b),cr(a-c,p-c)]); q=np.where(q.sum(0)>0,q,-q); w[i]=np.argmax(q.min(0)/q.sum(0))
bad=E["share"][w]<.998; print("cells",K,"in half-empty EIRENE cells:",bad.sum())
pick=lambda e,m:np.where(bad,m,e[w])
bg={"solver":(s["n"],s["u"][:,0],s["u"][:,1],s["T"]),
    "eirene":(pick(E["n_"+k],s["n"]),pick(E["ur_"+k],s["u"][:,0]),pick(E["uz_"+k],s["u"][:,1]),pick(E["T_"+k],s["T"]))}
bg["eirene_n"]=(bg["eirene"][0],)+bg["solver"][1:]; bg["eirene_u"]=(s["n"],bg["eirene"][1],bg["eirene"][2],s["T"])
key=lambda p:(round(p[0],9),round(p[1],9)); pan={(key(x),key(y)):i for i,(x,y) in enumerate(zip(P["p0"],P["p1"]))}
edge={(int(t[i]),int(t[(i+1)%3])):(j,i) for j,t in enumerate(tr.tri) for i in range(3)}
nb=np.empty((K,3),np.int32); et=np.zeros(B,np.int32); el=np.zeros(B,np.int32)
for (u,v),(j,i) in edge.items():
    o=edge.get((v,u))
    if o: nb[j,i]=o[0]
    else: q=pan[key(tr.nodes[u]),key(tr.nodes[v])]; nb[j,i]=-1-q; et[q]=j; el[q]=i
lab=P["label"]; z=panel_zeta(P,.3,A); src=np.where((lab=="gate1")|(lab=="gate2"),P["length"],0); cum=np.cumsum(src)/src.sum(); cum[-1]=1
lib=ctypes.CDLL("/tmp/claude-2538070/mc.so"); lib.run.restype=ctypes.c_long; p=lambda x:x.ctypes.data_as(ctypes.c_void_p); L=ctypes.c_long; N=int(float(sys.argv[1]))//64*64
for name in which:
    nn,ux,uy,T=[np.ascontiguousarray(x,float) for x in bg[name]]; nu,ux,uy,T=M.RATE_EIRENE*nn/v0,ux/v0,uy/v0,T/300
    ab,ar,tl=np.zeros(B),np.zeros(B),np.zeros(K); t=time.time()
    lib.run(L(N),L(11),p(tr.nodes),p(tr.tri),p(nb),p(et),p(el),L(B),p(cum),p(z),p(nu),p(ux),p(uy),p(T),p(ab),p(ar),p(tl))
    f=[ab[lab==g].sum()/N for g in("pump","gate1","gate2")]
    print("background",name,"pumped/gate1/gate2",np.round(f,5),"+-",round((.24/N)**.5,5),"| solver",[round(float(s["fractions"][i]),5) for i in("pumped","gate1","gate2")],"EIRENE [0.37686, 0.33395, 0.28919]","%.0f s"%(time.time()-t),flush=True)
