import sys, numpy as np
src = open("/tmp/claude-2538070/hotgas/scripts/slab.py").read(); a, b = src.split("res = {", 1)
extra = '''
def mom4(F):
    """n, u, T, Tx, Q = <c_x c^2> per molecule"""
    n, u, T = moments(F); Tx = 2*((F[0]@(wv*v*v))/np.maximum(n, 1e-300)-u*u); return n, u, np.maximum(T, 1e-3), np.maximum(Tx, 1e-3), 2*heat(F, u)/np.maximum(n, 1e-300)
def gain(A, B, level):
    """products of one isotropic collision between groups A and B (Maxwell molecules): density 1. level 0: Maxwellian with the exact momentum and energy; 2: also the exact stress and heat flux of the Boltzmann gain."""
    _, u, T, Tx, Q = A; _, w, S, Sx, R = B; U = (u+w)/2; Ts = (T+S)/2+(u-w)**2/6; one_ = np.ones(C)
    if level == 0: return maxw(one_, U, Ts)
    dev = ((Tx-T)+(Sx-S))/4; X, Y = Ts+dev, Ts-dev/2; f = maxw(one_, U, X)[0]
    q = ((Q+R)/3+5/12*(Tx-Sx)/2*(u-w))/2; M = maxw(one_, U, Ts); k = shak(one_, U, Ts, q, 0.); return f+k[0]-M[0], f*Y[:, None]+k[1]-M[1]
def gens(pr, G, level, hh=False, tol=1e-6):
    """h_k + c -> 2 h_(k+1); hh: h_j + h_k -> 2 h_(max+1); after G collisions into c."""
    Ic, Ih = inflow(0), inflow(1); O = [np.zeros((C, 2*Nv))]*2; zero = [0*x for x in Ih]; Z = np.zeros(C); m = None
    Fc, _, Jc, Ec = sweep(O, Z, Ic, back=lambda J: (1-zeta)*J); c = mom4(Fc); qc = heat(Fc, c[1]); H = [(Z, Z, np.ones(C), np.ones(C), Z)]*G; r = lambda A, B: tau*Kpair(np.sqrt(1.5*(A[2]+B[2])+(A[1]-B[1])**2))
    for it in range(20000):
        Jh = Eh = 0.; ch = Z; gk = [O]*(G+1); new_H = []
        def add(i, w, g): gk[i] = [x+w[:, None]*y for x, y in zip(gk[i], g)]
        if hh:
            for j in range(G):
                for k in range(j+1): add(max(j, k)+1, (1 if j == k else 2)*r(H[j], H[k])*H[j][0]*H[k][0], gain(H[j], H[k], level))
        for k in range(G):
            kr = r(H[k], c); loss = kr*c[0]+(sum(r(H[k], H[j])*H[j][0] for j in range(G)) if hh else 0)
            F, _, J, E = sweep(gk[k], loss, Ih if k == 0 else zero, back=lambda J: 0.); h = mom4(F); Jh += J; Eh += E; new_H.append(h); ch = ch+kr*h[0]; add(k+1, 2*kr*c[0]*h[0], gain(h, c, level))
        H = new_H; cc = tau*c[0]*nuT(c[2])
        Fc, _, Jc, Ec = sweep([cc[:, None]*x+y for x, y in zip(shak(c[0], c[1], c[2], qc, pr), gk[G])], cc+ch, Ic, back=lambda J: (1-zeta)*(J+Jh)); c = mom4(Fc); qc = heat(Fc, c[1])
        t0 = sum(np.stack([x[0], x[0]*x[1], x[0]*(1.5*x[2]+x[1]**2)]) for x in H+[c]); n = t0[0]; T = 2/3*(t0[2]/n-(t0[1]/n)**2); new = np.r_[n, c[2]]
        if m is not None and it > 3 and np.abs(new/m-1).max() < tol: break
        m = new
    J = Jc+Jh; print("   density shares c, h0..:", [round(float((x[0]/n).mean()), 3) for x in [c]+H]); return n, t0[1]/n, T, zeta*J/fl.sum(), Ec+Eh-(1-zeta)*J*2, it
'''
i = b.index("}"); runs = eval(sys.argv[7]); b = '"Shakhov": one(2/3), ' + ', '.join('"G%d level %d%s": gens(2/3, %d, %d, %s)' % (G, l, " hh" if q else "", G, l, bool(q)) for G, l, q in runs) + b[i:]
exec(compile(a+extra+"\nres = {"+b, "gen3", "exec"))
