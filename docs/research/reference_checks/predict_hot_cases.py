"""DG prediction for the EIRENE cases shielded_kn2p5_coll_hotwall and _hotgas, made before they ran (2026-12-24)."""
import sys
from pathlib import Path
import numpy as np
W = str(Path(__file__).resolve().parents[3]); sys.path.insert(0,W)
from radiosity.geometry import load_geometry
from collisions import dvm
geo=load_geometry(W+"/geometries/jt60sa_subdivertor.toml"); A={"gate1":.5,"gate2":.5}; m=None; n=3.6e19
hot={"gate1":{"n":n,"T":1500.,"V":(-500.,-500.,0.)},"gate2":{"n":n,"T":1000.,"V":(300.,-500.,0.)}}; cold={g:{"n":n,"T":300.} for g in A}
for name,g,Tw in (("hotwall",cold,812.),("hotgas",hot,300.)):
    for rate,pr in ((0,1.),(dvm.RATE_EIRENE,1.),(dvm.RATE_EIRENE,2/3)):
        s=dvm.solve(geo,.01,g,rate=rate,absorbance=A,D=48,S=16,mesh=m,accelerate=rate>0,T_wall=Tw,T_reflect={x:Tw for x in A},tol=1e-5,prandtl=pr); m=s["mesh"]; w=m.area
        print(name,"no collisions" if rate==0 else "Pr %.2f"%pr,[round(float(x),5) for x in s["fractions"].values()],"mean n %.4g T %.1f (mass weighted) T range %.0f..%.0f"%(np.average(s["n"],weights=w),np.average(s["T"],weights=w*s["n"]),s["T"].min(),s["T"].max()),"%.1f s"%s["time_solve"],flush=True)
