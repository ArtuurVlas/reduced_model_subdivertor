"""Is the particle balance of D really closed? Budget (sources + core - walls - unsolved) against the real rise of the content of the plasma, in A; needs b2mndr_tally 1 and b2mndt_var_style 0.
balance_check.py <case>=<time step> ... (first 20 steps left out)"""
import re,sys,numpy as np
e=1.602176634e-19
for r, dt in ((a.rsplit("=", 1)[0], float(a.rsplit("=", 1)[1])) for a in sys.argv[1:]):
    T={k:[] for k in ("b2stbr_sna_reg","resco_reg","nareg","fnareg")}
    for l in open(f"{r}/run.log",errors="replace"):
        k=l[:15].split(" ")[0]
        if k in T:T[k].append([float(x) for x in re.findall(r"[-+]?\d\.\d+E[-+]\d+",l)])
    N=min(map(len,T.values()));T={k:np.array(v[:N]) for k,v in T.items()};f=T["fnareg"][:,14:]*e
    s=T["b2stbr_sna_reg"][:,5]*e;q=T["resco_reg"][:,5]*e;n=T["nareg"][:,5]
    w=-f[:,1]+f[:,4]-f[:,7]-f[:,9]+f[:,11:].sum(1);st=s+f[:,8]-w-q
    rise=np.diff(n)*e/dt
    print(r,N)
    for lag in (0,):
        i=np.arange(min(20, N // 4),N-2); x=st[i+1+lag]; d=rise[i]-x
        print("  rise %.0f budget %.0f diff %.0f, scatter of diff %.0f, corr %.4f"%(rise[i].mean(),x.mean(),d.mean(),d.std(),np.corrcoef(rise[i],x)[0,1]))
