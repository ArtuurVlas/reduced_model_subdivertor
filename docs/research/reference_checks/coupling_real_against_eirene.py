import json,re,numpy as np
T='/scratch/leuven/380/vsc38070/coupling_test/'
ex=lambda d:[json.load(open(T+d+'/loop%d/exchange.json'%k)) for k in (1,2,3)]
R,E=ex('rep_real'),ex('rep_energy')
tot=lambda d:sum(d['made'])+sum(d['down'])
q={'made below':lambda d:sum(d['made']),'down g1':lambda d:d['down'][0],'down g2':lambda d:d['down'][1],'T down g1':lambda d:d['T'][0],'T down g2':lambda d:d['T'][1],'source':tot}
for n,f in q.items():
    a,b=np.array([f(d) for d in R]),np.array([f(d) for d in E]); r=100*(a/b-1)
    print('%-11s real %.4g eirene %.4g  change %+.1f +- %.1f %%'%(n,a.mean(),b.mean(),r.mean(),r.std(ddof=1)/3**.5))
fr=np.array([list(map(float,m)) for m in re.findall(r'pumped ([\d.]+), up ([\d.]+) ([\d.]+);',open(T+'rep_real.txt').read())])
e=np.array([.3161,.3621,.3218])      # note on the coupling, table of rep_energy
print('real',fr.mean(0).round(4),(fr.std(0,ddof=1)/3**.5).round(5),'change %',(100*(fr.mean(0)/e-1)).round(1))
print('pumped per s: real %.4g, eirene %.4g'%(np.mean([f[0]*tot(d) for f,d in zip(fr,R)]),.3161*np.mean([tot(d) for d in E])))
g=lambda d:np.array([list(map(float,open(T+d+'/loop%d/return.txt'%k).read().split(','))) for k in (1,2,3)])
a,b=g('rep_real'),g('rep_energy')
print('returned real',a.mean(0),'eirene',b.mean(0),'change %',(100*(a/b-1)).mean(0).round(1))
print('asked back against what EIRENE got, %',(100*(a[:,:2].mean(0)/np.array([2.51126e21,1.84497e21])-1)).round(1))
