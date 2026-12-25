s = open("/tmp/claude-2538070/hotgas/scripts/cross.py").read().split("P = {")[0]; exec(s)
E = np.exp(np.linspace(np.log(.004), np.log(3), 40)); q = np.array([Q(x)[1] for x in E]); qm = np.array([Q(x)[0] for x in E])   # E in cm, eV
for T, ref in ((300, 12.6), (812, None), (1160, None)):
    x = np.linspace(.05, 5, 2000); e_ = x*x*kB*T/e; Y = np.interp(np.log(e_), np.log(E), q); D = (x**7*Y*np.exp(-x*x)).sum()*(x[1]-x[0])
    # mu = 5/8 sqrt(pi m k T) / (int x^7 exp(-x^2) Qv dx)
    print("T %g  mu(SG potential, D2) %.2f uPa s, measured %s" % (T, 5/8*sqrt(pi*mD2*kB*T)/D*1e6, ref))
