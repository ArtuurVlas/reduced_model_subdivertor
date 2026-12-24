exec(open("/tmp/claude-2538070/s/451458567282/scratchpad/noise.py").read().split('K=["30"')[0])
kB=1.380649e-23; e=1.602176634e-19; m=2*2.014*1.66053906892e-27
for name in ("shielded_kn10_nocoll","shielded_kn10_coll_gates"):
    r=load(name); d=R+name+"/"; f44={k.replace(" ",""):v for k,v in read_eirene_data_fields(d+"fort.44").items()}
    i=np.array([s for _,x in seg.values() for s in x])-1
    arr=sum(f44["wldnm(%d)"%s][i] for s in(8,9)); ear=sum(f44["ewldm(%d)"%s][i] for s in(8,9)) ; em=sum(f44["wldrm(%d)"%s][i] for s in(8,9))
    n=r["ntot"]; V=r["area"]; Tm=np.sum(n*V*r["T"])/np.sum(n*V); u2=np.sum(n*V*r["v"]**2)/np.sum(n*V)
    nu=n*4.508e-16; coll=np.sum(n*nu*V)
    print("== %s\n T density mean %.1f K; flow energy as temperature (m u^2/3k) %.2f K"%(name,Tm,m*u2/3/kB))
    print(" arriving molecules %.3e /(s m), collisions %.3e /(s m) -> %.2f collisions per wall hit"%(arr.sum(),coll,coll/arr.sum()))
    print(" ewldm sum %.4e ; per arriving molecule %.4e  (2kT at 300 K = %.4e J = %.4f eV)"%(ear.sum(),ear.sum()/arr.sum(),2*kB*300,2*kB*300/e))
    print(" collision energy turnover 1.5kT*coll = %.3f W/m"%(coll*1.5*kB*Tm))
