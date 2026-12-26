"""Pump surface 103 of the production runs run1-run10 (fort.44, read only): D2 arriving minus leaving, plus the D2 made there from D atoms, against the 5 % of the input. EIRENE reader modules."""
import os,sys,numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__))); sys.argv=sys.argv[:1]
exec(open("noise.py").read().split('K=["30"')[0])
for k in range(1,11):
    e={q.replace(" ",""):np.asarray(v,float) for q,v in read_eirene_data_fields(R+"run%d/fort.44"%k).items() if q.startswith("wld")}
    m,a,rm,ra=(e[q+"(0)"][102] for q in("wldnm","wldna","wldrm","wldra")); b=(e["wldna(0)"][73]-e["wldra(0)"][73])/2
    print("run%-3d D2 hits %.4g D hits %.4g | arriving-leaving D2 %.3f %% ; + D2 from D (5 %% of D absorbed) %.3f %% -> sum %.4f %% ; D reflected fast %.3f; D2 made at 74 %.3g"%(k,m,a,100*(m-rm)/m,100*(.95*a-ra)/2/m,100*(m-rm+(.95*a-ra)/2)/m,ra/a,b))
