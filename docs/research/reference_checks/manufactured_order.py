"""Why the order at Kn 0.01 is below 2 for two streams: the solver has one collision rate per triangle, which leaves (rate of the triangle - local rate) x (distance from equilibrium).
Without that distance (local Maxwellian) or with uniform density (one rate everywhere) the order is 2."""
import sys
from pathlib import Path
import numpy as np
W = Path(__file__).resolve().parents[3]; sys.path[:0] = [str(W), str(Path(__file__).parent)]
from collisions import manufactured as mm
from manufactured_study import mesh
p=np.pi
one=mm.Mixture(lambda x,y:(1+.5*np.sin(p*x)*np.cos(p*y), .3+.2*y, .2-.3*x, 1+.3*x+.2*y))
two=mm.two_streams(1.0)
flat=mm.Mixture(*[(lambda x,y,q=q,n=two: (lambda v: (v[0]*1.5/(two.parts[0](x,y)[0]+two.parts[1](x,y)[0]), *v[1:]))(q(x,y))) for q in two.parts])   # the same, density made uniform: one rate everywhere
for name,f in (("local Maxwellian",one),("two streams, uniform density",flat),("two streams",two)):
    old=None
    for lev in range(5):
        m=mesh(lev,8); s=mm.solve(f,m,.01,1.,accelerate=True,tol=1e-7,S=12); e=mm.errors(s,f,1e19,300.)
        print(name,m.K,{k:f"{e[k][0]:.2e}"+(f" ({np.log2(old[k][0]/e[k][0]):.2f})" if old else "") for k in ("n","ux","T","mean n","mean T","Pxy","Qx")},flush=True); old=e
