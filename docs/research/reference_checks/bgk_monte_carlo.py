import sys, ctypes, time, numpy as np
W="/data/leuven/380/vsc38070/reduced_model_subdivertor/.worktrees/collision-research"; sys.path.insert(0,W)
from radiosity.geometry import load_geometry
import collisions.moc as M
from radiosity.solver import panel_zeta
geo=load_geometry(W+"/geometries/jt60sa_subdivertor.toml"); A={"gate1":.5,"gate2":.5}; Kn=2.5; n=9e19/Kn
s=M.solve(geo,.007,{g:{"n":n,"T":300.} for g in A},absorbance=A,tol=1e-6); tr=s["tracks"]; P=s["panels"]
free=M.solve(geo,.007,{g:{"n":n,"T":300.} for g in A},absorbance=A,tracks=tr,rate=0)
v0=np.sqrt(2*M.K_B*300/M.M_D2); K,B=tr.K,tr.B
key=lambda p:(round(p[0],9),round(p[1],9)); pan={(key(a),key(b)):i for i,(a,b) in enumerate(zip(P["p0"],P["p1"]))}
edge={(int(t[i]),int(t[(i+1)%3])):(k,i) for k,t in enumerate(tr.tri) for i in range(3)}
nb=np.empty((K,3),np.int32); et=np.zeros(B,np.int32); el=np.zeros(B,np.int32)
for (u,v),(k,i) in edge.items():
    o=edge.get((v,u))
    if o: nb[k,i]=o[0]
    else: q=pan[key(tr.nodes[u]),key(tr.nodes[v])]; nb[k,i]=-1-q; et[q]=k; el[q]=i
lab=P["label"]; z=panel_zeta(P,.3,A); src=np.where((lab=="gate1")|(lab=="gate2"),P["length"],0); cum=np.cumsum(src)/src.sum(); cum[-1]=1
lib=ctypes.CDLL("/tmp/claude-2538070/mc.so"); lib.run.restype=ctypes.c_long; p=lambda a:a.ctypes.data_as(ctypes.c_void_p)
N=int(float(sys.argv[1]))//64*64; L=ctypes.c_long
for name,nu in(("free",np.zeros(K)),("collisions",M.RATE_EIRENE*s["n"]/v0)):
    ab,ar,tl=np.zeros(B),np.zeros(B),np.zeros(K); ux,uy,T=(s["u"][:,0]/v0).copy(),(s["u"][:,1]/v0).copy(),s["T"]/300
    t=time.time(); c=lib.run(L(N),L(7),p(tr.nodes),p(tr.tri),p(nb),p(et),p(el),L(B),p(cum),p(z),p(nu),p(ux),p(uy),p(T),p(ab),p(ar),p(tl))
    f=[ab[lab==g].sum()/N for g in("pump","gate1","gate2")]; m=(free if name=="free" else s)["fractions"]
    nm=tl/tr.area*(src.sum()*n/(2*np.sqrt(np.pi)))/N; d=nm/(free if name=="free" else s)["n"]-1
    print(name,"MC",np.round(f,5),"+-",round((.24/N)**.5,5),"solver",[round(float(m[i]),5) for i in("pumped","gate1","gate2")],"absorbed",ab.sum()/N,"n MC/solver-1: mean %.2e rms %.2e"%(np.average(d,weights=tr.area),np.average(d**2,weights=tr.area)**.5),"coll/particle %.2f"%(c/N),"%.0f s"%(time.time()-t),flush=True)
