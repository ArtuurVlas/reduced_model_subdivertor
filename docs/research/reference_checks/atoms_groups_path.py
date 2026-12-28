"""Free path in a case, from the collision rates (as in the review): python3 docs/research/reference_checks/atoms_groups_path.py <shape:case> <mesh if there is no simulation yet>"""
import sys; sys.path[:0]=[".","docs/research/reference_checks"]
import numpy as np, atoms_groups_cases as C
from collisions import atoms, dvm, gas
from collisions.atoms import M_D, M_D2
from radiosity.mesh import build_mesh
K=1.380649e-23
shape,which=sys.argv[1].split(":"); geo,h0,m0,gates,D,wall,pairs,z,sim,*_=C.case(shape,which)
if sim is None:
    P,no,tri,_=build_mesh(geo,float(sys.argv[2])); m=dvm.Mesh(no,tri,P,24)
    s=atoms.solve(geo,h0,gates,atoms=D,reflection=wall,mesh=m,pairs=pairs,rate=gas.self_rate,zeta_pump=z,ratio=2.,outer=100); a=s["atoms"]
    n1,n2,T1,T2=a["n"],s["n"],a["T"],s["T"]; w=m.area
else: (n1,n2),(T1,T2),w=sim["n"],sim["T"],m0.area
r=atoms.Rates("real"); v2=np.sqrt(8*K*T2/np.pi/M_D2); v1=np.sqrt(8*K*T1/np.pi/M_D)
km=np.array([r.meet.momentum(np.array([K*(a/M_D+b/M_D2)]),np.array([0.]))[0] for a,b in zip(T1,T2)])
l2=v2/(n2*gas.pair_rate(2*T2,0.)+n1*km); l1=v1/(n2*km+n1*r.own(T1)*2)
print(sys.argv[1:],"from the","simulation" if sim else "model","; free path [mm] min median max: D2",[round(float(f(l2))*1e3,1) for f in (np.min,np.median,np.max)],"D",[round(float(f(l1))*1e3,1) for f in (np.min,np.median,np.max)],"n D2 %.3g"%np.average(n2,weights=w))
