"""Slab test: gas (300 K, density n) and a hot group (share of the flux, temperature Th) enter from the left, the right wall pumps zeta and reflects at 300 K.
DSMC against BGK, Shakhov, hot-and-cold two-population BGK (pairwise model of Bobylev et al. 2018, no fitted numbers) and a collisionless hot group.
args: tau (= EIRENE rate * n * L / v0), Th/300K, hot flux share, molecule (maxwell | phelps:<n L in m^-2 not needed>), N, steps"""
import sys, ctypes, time, numpy as np
from math import pi, sqrt
tau, Th, share, model, NP, steps = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), sys.argv[4], float(sys.argv[5]), int(sys.argv[6]); zeta = .3
kB, mD2, e = 1.380649e-23, 6.6904e-27, 1.602e-19; v0 = sqrt(2*kB*300/mD2)
EL = np.array([.1,.1334,.1778,.237,.316,.422,.562,.75,1,1.334,1.778,2.371,3.162,4.217,5.623,7.5,10,13.34,17.78,23.7,31.6,42.1,56.2,75,100,133.4,177.8,237,316,422,562,750,1000])
QM = np.array([19.8,18.9,18.2,17.4,16.6,15.6,14.7,13.6,12.5,11.4,10.35,9.43,8.25,7.15,6.15,5.15,4.25,3.43,2.68,2.1,1.59,1.19,.87,.63,.445,.315,.212,.136,.088,.055,.034,.0202,.0114])*1e-20
# pair rate K(g) in units of EIRENE's rate: Maxwell molecules with the same viscosity: 2
lg = np.linspace(-4, 6, 400); g = np.exp(lg)
def Kpair(g):
    if model == "maxwell": return 2*np.ones_like(np.asarray(g, float))
    E = .5*mD2*(np.asarray(g, float)*v0)**2/e; return np.exp(np.interp(np.log(np.maximum(E, 1e-9)), np.log(EL), np.log(QM)))*np.asarray(g, float)*v0/4.505e-16
Kt = Kpair(g); f0 = 1/(2*sqrt(pi)); nin = np.array([1., share/(1-share)/sqrt(Th)]); Tin = np.array([1., Th]); fl = nin*np.sqrt(Tin)*f0
# viscosity-matched rate at 300 K for the cold gas, units of tau (model gas): nu = p/mu
if model == "maxwell": nuT = lambda T: np.ones_like(T)
else:   # mu = 5 sqrt(pi m k T)/(8 D), D = (m/4kT)^4 int g^7 Qmu exp(-m g^2/4kT) dg, isotropic: Qmu = 2/3 Q  ->  nu/n = kT/mu
    x = np.linspace(.01, 6, 800); Tg = np.exp(np.linspace(np.log(.5), np.log(400), 120))
    # in reduced form: nu/n = (1/2) <K> with weight y^6 exp(-y^2), y = g/sqrt(2 T) (units v0) (check: K const -> 1/2 K)
    w = x**6*np.exp(-x*x); nu_ = np.array([.5*(w*Kpair(x*sqrt(2*T))).sum()/w.sum() for T in Tg]); nuT = lambda T: np.interp(np.log(T), np.log(Tg), nu_)
C, Nv = 320, 160; a = np.arcsinh(max(4.2*sqrt(Th), 5.)/.35); s = (np.arange(Nv)+.5)/Nv*a; v = .35*np.sinh(s); wv = .35*np.cosh(s)*a/Nv; v = np.r_[-v[::-1], v]; wv = np.r_[wv[::-1], wv]; R = v > 0
def maxw(n, u, T): n, u, T = [np.asarray(q, float)[..., None] for q in (n, u, T)]; f = n/np.sqrt(pi*T)*np.exp(-(v-u)**2/T); return f, f*T
def moments(F): n = F[0]@wv; u = F[0]@(wv*v)/np.maximum(n, 1e-300); E = (F[0]@(wv*v*v)+F[1]@wv)/np.maximum(n, 1e-300); return n, u, 2/3*(E-u*u)       # E = <v^2>, T = 2/3 (E - u^2)
def heat(F, u): c = v-u[:, None]; return .5*((c*c*c*F[0]+c*F[1])@wv)     # int c_x c^2 /2
def sweep(S, nu, left, wall_T=1., back=None, extra=0.):
    """S: source (nu * target), pair of (C, 2Nv); left: incoming pair; returns cell means, arriving flux at the right."""
    h = 1/C; F = [np.zeros((C, 2*Nv)) for _ in 'ab']; av = np.abs(v); e_ = nu[:, None]*h/av; ex = np.exp(-e_); q = np.where(e_ > 1e-6, (1-ex)/np.maximum(e_, 1e-30), 1-.5*e_); inv = np.where(e_ > 1e-6, (1-q)/np.maximum(nu[:, None], 1e-30), .5*h/av)
    g_ = [left[0].copy(), left[1].copy()]
    for i in range(C):
        for k in (0, 1): F[k][i, R] = (g_[k]*q[i]+S[k][i]*inv[i])[R]; g_[k] = g_[k]*ex[i]+S[k][i]*(h/av)*q[i]
    arr = [np.where(R, x, 0) for x in g_]; J = (arr[0]*wv*v).sum(); EJ = ((arr[0]*v*v+arr[1])*wv*v).sum()
    if back is None: return F, arr, J, EJ
    d = back(J); g_ = [d*x for x in wallM]
    for i in range(C-1, -1, -1):
        for k in (0, 1): F[k][i, ~R] = (g_[k]*q[i]+S[k][i]*inv[i])[~R]; g_[k] = g_[k]*ex[i]+S[k][i]*(h/av)*q[i]
    return F, arr, J, EJ
wallM = [np.where(~R, x, 0) for x in maxw(1., 0., 1.)]; wallM = [x/(-(wallM[0]*wv*v).sum()) for x in wallM]
def inflow(i): L = [np.where(R, x, 0) for x in maxw(nin[i], 0., Tin[i])]; k = fl[i]/(L[0]*wv*v).sum(); return [x*k for x in L]
def shak(n, u, T, q, pr): f, p = maxw(n, u, T); c = v-u[:, None]; T_ = T[:, None]; k = (1-pr)*4/5*q[:, None]*c/(n[:, None]*T_**2); r = (c*c)/T_; return f*(1+k*(r+1-2.5)), p*(1+k*(r+2-2.5))
# in these units p = n T/2, S-target: 1 + (1-Pr) (4/5) q.c/(n T^2) (c^2/T - 5/2); integrated over the plane: <c_perp^2>/T = 1, <c_perp^4>/<c_perp^2>/T = 2
def one(pr, coll=True, tol=1e-7):
    In = [x+y for x, y in zip(inflow(0), inflow(1))]; S, nu = [np.zeros((C, 2*Nv))]*2, np.zeros(C); m = None
    for it in range(20000):
        F, arr, J, EJ = sweep(S, nu, In, back=lambda J: (1-zeta)*J); n, u, T = moments(F); new = np.r_[n, T]
        if m is not None and np.abs(new/m-1).max() < tol: break
        m = new; nu = tau*n*nuT(T)*coll; S = [nu[:, None]*x for x in shak(n, u, T, heat(F, u), pr)]
    return n, u, T, zeta*J/fl.sum(), EJ-(1-zeta)*J*2, it
def two(pr, hot=True, tol=1e-7, struck_hot=True):
    """c: cold and everything from the wall; h: what entered hot. Same molecule, labels kept in a collision."""
    Ic, Ih = inflow(0), inflow(1); Sc = Sh = [np.zeros((C, 2*Nv))]*2; nc_ = nh_ = np.zeros(C); m = None
    for it in range(20000):
        Fh, _, Jh, Eh = sweep(Sh, nh_, Ih); d = [None]
        # h goes back only through its collisions: sweep left without wall source
        B, _, _, _ = sweep(Sh, nh_, Ih, back=lambda J: 0.); Fh = B
        Fc, _, Jc, Ec = sweep(Sc, nc_, Ic, back=lambda J: (1-zeta)*(J+Jh)); nc, uc, Tc = moments(Fc); nh, uh, TT = moments(Fh); TT = np.maximum(TT, 1e-3)
        n = nc+nh; u = (nc*uc+nh*uh)/n; new = np.r_[n, Tc]
        if m is not None and np.abs(new/m-1).max() < tol: break
        m = new; du2 = (uc-uh)**2; gbar = np.sqrt(1.5*(Tc+TT)+du2); K = tau*Kpair(gbar)*hot       # lambda(g) = g Qm(g) at the mean relative speed (their eq. 16)
        ccr, chr_, hcr, hhr = tau*nc*nuT(Tc), K*nh, K*nc, tau*nh*nuT(TT)*hot
        um, Tm = (uc+uh)/2, (Tc+TT)/2+du2/6                                       # a = b = 1/2, gamma = m/12 (T in units of v0^2: 1/6)
        a1, a2 = shak(nc, uc, Tc, heat(Fc, uc), pr), maxw(nc, um, Tm); b1, b2 = maxw(nh, uh, TT), maxw(nh, um, Tm)
        Sc = [ccr[:, None]*x+chr_[:, None]*y for x, y in zip(a1, a2)]; nc_ = ccr+chr_; Sh = [hhr[:, None]*x+hcr[:, None]*y for x, y in zip(b1, b2)]; nh_ = hhr+hcr
    T = (nc*Tc+nh*TT)/n+2/3*(nc*(uc-u)**2+nh*(uh-u)**2)/n; J = Jc+Jh
    return n, u, T, zeta*J/fl.sum(), Ec+Eh-(1-zeta)*J*2, it
res = {"free": one(1., False), "BGK": one(1.), "Shakhov": one(2/3), "hot free + Shakhov": two(2/3, False), "2-pop BGK": two(1.), "2-pop Shakhov": two(2/3)}
lib = ctypes.CDLL("/tmp/claude-2538070/hotgas/so/slab.so"); lib.run.restype = ctypes.c_long; D, L_ = ctypes.c_double, ctypes.c_long; p = lambda a: a.ctypes.data_as(ctypes.c_void_p)
Cd = max(40, int(8*tau)); Wt = res["Shakhov"][0].mean()/NP; dt = min(.4/Cd*2, .1/max(tau, 1)); mom, spec, B = np.zeros((Cd, 4)), np.zeros(100), 10; out = np.zeros((B, 4)); t = time.time(); skip = steps//4
Kt_ = np.ascontiguousarray(Kt*tau); N = lib.run(L_(1), L_(steps), L_(skip), D(dt), D(Wt), L_(Cd), L_(2), p(nin), p(Tin), D(zeta), L_(len(lg)), D(lg[0]), D(lg[1]-lg[0]), p(Kt_), D(Kt_.max()*1.0001), L_(int(5*NP)), p(mom), p(out), p(spec), L_(100), L_(B))
tt = dt*(steps-skip)/B; fr = out[:, 0]*Wt/tt/fl.sum(); ew = out[:, 2]*Wt/tt; nD = mom[:, 0]*Wt*Cd/(steps-skip); uD = mom[:, 1]/mom[:, 0]; TD = 2/3*(mom[:, 2]/mom[:, 0]-uD**2)
E = lambda x: x.std(ddof=1)/sqrt(B)
print("tau %g Th %g share %g %s | nu(300 K) %.3f | DSMC %d mol %d cells %.0f s" % (tau, Th, share, model, nuT(np.ones(1))[0], N, Cd, time.time()-t))
print("%-20s pumped %.4f +- %.4f  energy to wall %.4f +- %.4f  mean n %.4f T %.2f  n(left,mid,right) %s T %s" % ("DSMC", fr.mean(), E(fr), ew.mean(), E(ew), nD.mean(), (nD*TD).sum()/nD.sum(), nD[[0, Cd//2, -1]].round(3), TD[[0, Cd//2, -1]].round(2)))
xd = (np.arange(Cd)+.5)/Cd; xs = (np.arange(C)+.5)/C
for k, r in res.items():
    d = np.interp(xd, xs, r[0])/nD-1; print("%-20s pumped %.4f            energy to wall %.4f            mean n %.4f T %.2f  n rms error %.2f %%  T rms error %.1f %%  (%d sweeps)" % (k, r[3], r[4], r[0].mean(), (r[0]*r[2]).sum()/r[0].sum(), 100*sqrt((d**2).mean()), 100*sqrt(((np.interp(xd, xs, r[2])/TD-1)**2).mean()), r[5]))
