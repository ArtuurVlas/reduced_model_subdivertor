import re, numpy as np
R="/data/leuven/380/vsc38070/solps-iter/runs/JT60SA_narrow_Donly/shielded_kn%s_coll/run.log"
E=np.load("/tmp/claude-2538070/eirene.npz"); print(E.files)
t=E["tri"]; a=.5*abs(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]))
for k,Kn in (("30",30),("10",10),("5",5),("2p5",2.5)):
    s=open(R%k).read()
    r1=[float(x) for x in re.findall(r"RESN= +(\S+)",s)]; r2=[float(l.split()[-1]) for l in re.findall(r"RESDEN: TOT, DEL, REL(.*)",s)]
    m=min(len(r1),len(r2)); q=np.array(r1[-m:])/np.array(r2[-m:]); q=q[len(q)//4:]
    n=E["n_%s_coll"%k]; ok=n>0; n,A=n[ok],a[ok]
    w={"volume":A,"sqrt(n A)":np.sqrt(n*A),"n A":n*A}
    print("Kn",Kn,"rate used 1/s %.1f +- %.1f (%d its)"%(q.mean(),q.std()/len(q)**.5,len(q)),"/(4.505e-16 * mean n):",{i:round(float(q.mean()/(4.505e-16*np.average(n,weights=x))),3) for i,x in w.items()})
