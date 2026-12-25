import sys, numpy as np
src = open("/tmp/claude-2538070/hotgas/scripts/slab_fineS.py").read(); a, b = src.split("res = {", 1)
extra = '''
def gens(pr, G, tol=1e-7):
    """c + groups by number of collisions with hot ones (order of scattering): h_k + c -> 2 h_(k+1); after G collisions back into c."""
    Ic, Ih = inflow(0), inflow(1); O = [np.zeros((C, 2*Nv))]*2; zero = [0*x for x in Ih]; Sc, nc_ = O, np.zeros(C); m = None; nc, uc, Tc, qc = None, None, None, None
    for it in range(20000):
        S, Jh, Eh, tot, ch, gain = O, 0., 0., np.zeros((3, C)), np.zeros(C), O
        if nc is not None:
            gk = O
            for k in range(G):
                # the loss rate depends on the mean relative speed, so on the group itself: from the last iteration
                kr = rates[k] if rates is not None else tau*2*np.ones(C)
                F, _, J, E = sweep(gk, kr*nc, Ih if k == 0 else zero, back=lambda J: 0.); nk, uk, Tk = moments(F); Tk = np.maximum(Tk, 1e-3); Jh += J; Eh += E
                tot += np.stack([nk, nk*uk, nk*(1.5*Tk+uk**2)]); du2 = (uc-uk)**2; newr[k] = tau*Kpair(np.sqrt(1.5*(Tc+Tk)+du2)); ch = ch+kr*nk
                M = maxw(nk, (uc+uk)/2, (Tc+Tk)/2+du2/6); gk = [2*(kr*nc)[:, None]*x for x in M]
            gain = gk; rates = newr.copy()
        Fc, _, Jc, Ec = sweep([x+y for x, y in zip(Sc, gain)], nc_+ch, Ic, back=lambda J: (1-zeta)*(J+Jh)); nc, uc, Tc = moments(Fc); qc = heat(Fc, uc)
        if it == 0: rates, newr = None, np.ones((G, C))
        t0 = tot+np.stack([nc, nc*uc, nc*(1.5*Tc+uc**2)]); n = t0[0]; T = 2/3*(t0[2]/n-(t0[1]/n)**2); new = np.r_[n, Tc]
        if m is not None and it > 3 and np.abs(new/m-1).max() < tol: break
        m = new; nc_ = tau*nc*nuT(Tc); Sc = [nc_[:, None]*x for x in shak(nc, uc, Tc, qc, pr)]
    J = Jc+Jh; return n, t0[1]/n, T, zeta*J/fl.sum(), Ec+Eh-(1-zeta)*J*2, it
'''
b = b.replace('"2-pop Shakhov": two(2/3)}', '"2-pop Shakhov": two(2/3), **{"gen %d Shakhov" % G: gens(2/3, G) for G in (1, 2, 4, 6)}}')
exec(compile(a+extra+"\nres = {"+b, "gen", "exec"))
