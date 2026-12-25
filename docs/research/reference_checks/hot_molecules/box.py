"""Uniform gas: share x of the molecules at Th (isotropic Maxwellian) in gas at 1 (300 K), Maxwell molecules, pair rate K = 2, time in 1/(n rate). DSMC against BGK, two species pairwise, groups by collisions.
Compared: mean speed (flux to a wall) and the energy distribution (share of molecules below / above limits)."""
import sys, numpy as np
x, Th, N = float(sys.argv[1]), float(sys.argv[2]), int(float(sys.argv[3])); rng = np.random.default_rng(1)
V = rng.normal(size=(N, 3))*np.sqrt(.5); V[:int(x*N)] *= np.sqrt(Th); Tm = 1-x+x*Th
c = np.exp(np.linspace(np.log(1e-3), np.log(8*np.sqrt(Th)), 6000)); w = np.gradient(c)*4*np.pi*c*c
f = lambda T: np.exp(-c*c/T)/(np.pi*T)**1.5
lim = [2., 5., 20.]; q = lambda F: [(w*c*F).sum()]+[(w*F)[c*c > l].sum() for l in lim]
dt = .02; steps = 150; out = {}; t = 0.
bgk = (1-x)*f(1.)+x*f(Th)
# two species: (n, T, distribution); groups: list
C2, H2 = (1-x)*f(1.), x*f(Th); G = 10; g = [(1-x)*f(1.)]+[x*f(Th)]+[0*c]*(G-1)       # g[0] = cold, g[1+k] = h_k
e = lambda F: (2/3*(w*c*c*F).sum()/max((w*F).sum(), 1e-300)); nn = lambda F: (w*F).sum()
for s in range(steps+1):
    if s in (0, 15, 50, 100, 150):
        v2 = (V**2).sum(1); D = [np.sqrt(v2).mean()]+[(v2 > l).mean() for l in lim]
        print("t %.1f  mean T %.2f" % (t, Tm))
        for nm, F in (("DSMC", None), ("BGK", bgk), ("two species", C2+H2), ("groups 10", sum(g))): print("   %-12s mean speed %.4f   share with energy above 2 / 5 / 20 kT0: %s" % ((nm, *(lambda z: (z[0], np.round(z[1:], 4)))(D if F is None else q(F)))))
    k = rng.poisson(N*2*dt/2); i = rng.integers(0, N, 2*k)       # pairs, one after the other in small batches without repeats
    p = rng.permutation(N)[:2*min(k, N//2)].reshape(-1, 2); a, b = V[p[:, 0]], V[p[:, 1]]; r = np.linalg.norm(a-b, axis=1)/2; o = rng.normal(size=a.shape); o *= (r/np.linalg.norm(o, axis=1))[:, None]; m = (a+b)/2; V[p[:, 0]], V[p[:, 1]] = m+o, m-o
    n_sub = 4; h = dt/n_sub
    for _ in range(n_sub):
        bgk = bgk+h*(f(Tm)-bgk); nc, nh, Tc, TT = nn(C2), nn(H2), e(C2), e(H2); M = f((Tc+TT)/2); C2, H2 = C2+h*(nc*(nc*f(Tc)-C2)+2*nh*(nc*M-C2)), H2+h*(nh*(nh*f(TT)-H2)+2*nc*(nh*M-H2))
        n = [nn(z) for z in g]; T = [e(z) if n_ > 0 else 1. for z, n_ in zip(g, n)]; d = [n[0]*(n[0]*f(T[0])-g[0])]+[0*c]*G
        for j in range(1, G+1):
            d[0] = d[0]-2*n[j]*g[0]; d[j] = d[j]-2*n[0]*g[j]; to = j+1 if j < G else 0; d[to] = d[to]+4*n[0]*n[j]*f((T[0]+T[j])/2)
        g = [z+h*y for z, y in zip(g, d)]
    t += dt
