import sys, numpy as np
src = open("/tmp/claude-2538070/hotgas/scripts/slab.py").read(); a, b = src.split("res = {", 1)
extra = '''
def gens(pr, G, hh=True, tol=1e-7):
    """c + groups 0..G-1 by number of collisions with the cold gas: h_k + c -> 2 h_(k+1), after G collisions back into c. hh: collisions of the groups with each other, labels kept (pairwise model)."""
    Ic, Ih = inflow(0), inflow(1); O = [np.zeros((C, 2*Nv))]*2; zero = [0*x for x in Ih]; Z = np.zeros(C); m = None; H = None
    Fc, _, Jc, Ec = sweep(O, Z, Ic, back=lambda J: (1-zeta)*J); nc, uc, Tc = moments(Fc); qc = heat(Fc, uc); H = [(Z, Z, np.ones(C))]*G
    for it in range(20000):
        Jh = Eh = 0.; ch, gk, new_H = Z, O, []
        for k in range(G):
            nk, uk, Tk = H[k]; kr = tau*Kpair(np.sqrt(1.5*(Tc+Tk)+(uc-uk)**2)) if it else 2*tau*np.ones(C); loss, S = kr*nc, gk
            if hh:
                for j in range(G):
                    nj, uj, Tj = H[j]
                    if j == k: r = tau*nk*nuT(Tk); M = maxw(nk, uk, Tk)
                    else: r = tau*nj*Kpair(np.sqrt(1.5*(Tj+Tk)+(uj-uk)**2)); M = maxw(nk, (uj+uk)/2, (Tj+Tk)/2+(uj-uk)**2/6)
                    loss = loss+r; S = [x+r[:, None]*y for x, y in zip(S, M)]
            F, _, J, E = sweep(S, loss, Ih if k == 0 else zero, back=lambda J: 0.); nk, uk, Tk = moments(F); Tk = np.maximum(Tk, 1e-3); Jh += J; Eh += E; new_H.append((nk, uk, Tk))
            ch = ch+kr*nk; gk = [2*(kr*nc)[:, None]*x for x in maxw(nk, (uc+uk)/2, (Tc+Tk)/2+(uc-uk)**2/6)]
        H = new_H; cc = tau*nc*nuT(Tc)
        Fc, _, Jc, Ec = sweep([cc[:, None]*x+y for x, y in zip(shak(nc, uc, Tc, qc, pr), gk)], cc+ch, Ic, back=lambda J: (1-zeta)*(J+Jh)); nc, uc, Tc = moments(Fc); qc = heat(Fc, uc)
        t0 = sum(np.stack([x, x*y, x*(1.5*z+y**2)]) for x, y, z in H+[(nc, uc, Tc)]); n = t0[0]; T = 2/3*(t0[2]/n-(t0[1]/n)**2); new = np.r_[n, Tc]
        if m is not None and it > 3 and np.abs(new/m-1).max() < tol: break
        m = new
    J = Jc+Jh; print("   shares of the density c, h0..:", [round(float((x[0]/n).mean()), 3) for x in [(nc,)]+H]); return n, t0[1]/n, T, zeta*J/fl.sum(), Ec+Eh-(1-zeta)*J*2, it
'''
b = b.replace('"2-pop Shakhov": two(2/3)}', '"2-pop Shakhov": two(2/3), **{"gen %d%s" % (G, "+hh" if q else ""): gens(2/3, G, q) for G, q in ((4, True), (6, False), (6, True), (8, True))}}')
exec(compile(a+extra+"\nres = {"+b, "gen", "exec"))
