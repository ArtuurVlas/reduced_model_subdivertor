"""Does noise in the background shift the answer? A BGK iteration as in EIRENE (background = field of the previous iteration), with
few particles in many iterations or many particles in few. Units v0, 300 K. Use: python3 noise_bias.py <Kn> <iterations to skip> <seconds per chain>
First: gcc -O3 -march=native -ffast-math -shared -fPIC bgk_monte_carlo_moments.c -o /tmp/claude-2538070/bgkcheck/mc/mcm.so -lm
Kn 1, 14, 280 s: pumped 0.39633 +- 0.00023 with 3200 particles per iteration, 0.39633 +- 0.00025 with 32000 (EIRENE: 2e6 per iteration)."""
import sys, ctypes, time, numpy as np
W="/data/leuven/380/vsc38070/reduced_model_subdivertor/.worktrees/collision-research"; sys.path.insert(0,W)
from radiosity.geometry import load_geometry
import collisions.moc as M
from radiosity.solver import panel_zeta
Kn=float(sys.argv[1]); n0=9e19/Kn; A={"gate1":.5,"gate2":.5}
geo=load_geometry(W+"/geometries/jt60sa_subdivertor.toml"); s=M.solve(geo,.015,{g:{"n":n0,"T":300.} for g in A},rate=0,absorbance=A,D=24); tr=s["tracks"]; P=s["panels"]; K,B=tr.K,tr.B; v0=np.sqrt(2*M.K_B*300/M.M_D2)
key=lambda p:(round(p[0],9),round(p[1],9)); pan={(key(x),key(y)):i for i,(x,y) in enumerate(zip(P["p0"],P["p1"]))}
edge={(int(t[i]),int(t[(i+1)%3])):(j,i) for j,t in enumerate(tr.tri) for i in range(3)}
nb=np.empty((K,3),np.int32); et=np.zeros(B,np.int32); el=np.zeros(B,np.int32)
for (u,v),(j,i) in edge.items():
    o=edge.get((v,u))
    if o: nb[j,i]=o[0]
    else: q=pan[key(tr.nodes[u]),key(tr.nodes[v])]; nb[j,i]=-1-q; et[q]=j; el[q]=i
lab=P["label"]; z=panel_zeta(P,.3,A); src=np.where((lab=="gate1")|(lab=="gate2"),P["length"],0); inflow=src.sum()*n0*v0/(2*np.sqrt(np.pi))*.5; cum=np.cumsum(src)/src.sum(); cum[-1]=1
lib=ctypes.CDLL("/tmp/claude-2538070/bgkcheck/mc/mcm.so"); lib.run.restype=ctypes.c_long; p=lambda x:x.ctypes.data_as(ctypes.c_void_p); L=ctypes.c_long
print("cells",K,"free P",float(s["fractions"]["pumped"]),flush=True)
m=np.zeros((K,4)); lib.run(L(320000),L(77),p(tr.nodes),p(tr.tri),p(nb),p(et),p(el),L(B),p(cum),p(z),p(np.zeros(K)),p(np.zeros(K)),p(np.zeros(K)),p(np.ones(K)),p(np.zeros(B)),p(m)); q=(m[:,0]/tr.area*inflow/320000/v0)/s['n']; print('density MC/deterministic without collisions',np.median(q),q.std()); inflow/=np.median(q)
def chain(N,its,skip,start,seed,budget):
    n,ux,uy,T=start; out=[]; T0=time.time()
    for k in range(its):
        ab=np.zeros(B); m=np.zeros((K,4)); lib.run(L(N),L(seed+k),p(tr.nodes),p(tr.tri),p(nb),p(et),p(el),L(B),p(cum),p(z),p(M.RATE_EIRENE*n/v0),p(ux),p(uy),p(T),p(ab),p(m))
        out.append([ab[lab==g].sum()/N for g in("pump","gate1","gate2")])
        d=np.maximum(m[:,0],1e-30); n=m[:,0]/tr.area*inflow/N/v0; ux=m[:,1]/d; uy=m[:,2]/d; T=np.ascontiguousarray(np.maximum(2/3*(m[:,3]/d-ux**2-uy**2),1e-3)); ux,uy,n=map(np.ascontiguousarray,(ux,uy,n))
        if time.time()-T0>budget: break
    o=np.array(out[skip:]); b=max(1,len(o)//20); nb_=len(o)//b; e=o[:nb_*b].reshape(nb_,b,3).mean(1).std(0,ddof=1)/nb_**.5
    print("Kn",Kn,"N per iteration",N,"iterations",len(out),"skip",skip,"P g1 g2",o.mean(0).round(5),"+-",e.round(5),"lost",round(1-o.sum(1).mean(),6),"%.0f s"%(time.time()-T0),flush=True); return n,ux,uy,T
zero=(np.zeros(K),np.zeros(K),np.zeros(K),np.ones(K)); sk=int(sys.argv[2])
st=chain(200000,sk+3,sk,zero,1,200)
for N,its in((3200,100000),(32000,100000),(640000,100000)): chain(N,its,sk if N<1e5 else 2,st,1000+N,float(sys.argv[3]))
