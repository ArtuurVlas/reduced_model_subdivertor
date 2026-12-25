import sys, numpy as np
src = open("/tmp/claude-2538070/hotgas/scripts/slab.py").read(); a, b = src.split("res = {", 1)
extra = '''
def levels(pr, ratio, hh=True, tol=1e-6):
    """Energy groups: cold gas c + groups at fixed temperatures ratio^k up to Th. Products of a pair are spread evenly in temperature between the two partners (exact Boltzmann gain of
    two Maxwellians for Maxwell molecules without drift), put on the two nearest groups with number, momentum and energy exact. One Maxwellian as source per group."""
    N = int(np.ceil(np.log(Th)/np.log(ratio))); L = ratio**np.arange(N+1.); L[-1] = Th; Ic, Ih = inflow(0), inflow(1); O = [np.zeros((C, 2*Nv))]*2; zero = [0*x for x in Ih]; Z = np.zeros(C); m = None; I = np.arange(C); s_, w_ = (np.arange(16)+.5)/16, 1/16
    Fc, _, Jc, Ec = sweep(O, Z, Ic, back=lambda J: (1-zeta)*J); n0, u0, T0 = moments(Fc); G = [[n0, u0, T0]]+[[Z, Z, l*np.ones(C)] for l in L[1:]]; qc = heat(Fc, u0)
    for it in range(20000):
        A = np.zeros((N+1, 3, C)); loss = np.zeros((N+1, C)); Lv = np.tile(L[:, None], (1, C)); Lv[0] = G[0][2]; first = np.minimum(np.array([(L[1:, None] > 1.001*Lv[0]).argmax(0)+1]).ravel(), N)
        for i in range(N+1 if hh else 1):
            for j in range(max(i, 1), N+1):
                ni, ui, Ti = G[i]; nj, uj, Tj = G[j]; D2 = (ui-uj)**2; K = tau*Kpair(np.sqrt(1.5*(Ti+Tj)+D2))
                if i == j: r = tau*nuT(Tj)*nj; loss[j] += r; A[j] += r*nj*np.stack([np.ones(C), uj, 1.5*Tj+uj**2]); continue
                loss[i] += K*nj; loss[j] += K*ni; U = (ui+uj)/2; hi = Tj+D2/3
                for s in s_:
                    T_ = Ti+s*(hi-Ti); k = np.clip(np.array([(L[:, None] > T_).argmax(0)]).ravel(), first, N); k = np.where(T_ >= L[-1], N, k); lo = np.where(k == first, 0, k-1); lT = Lv[lo, I]; f = np.clip((T_-lT)/(Lv[k, I]-lT), 0, None); rr = 2*K*ni*nj*w_
                    for q, x in ((k, f), (lo, 1-f)):
                        for t_, y in enumerate((rr*x, rr*x*U, rr*x*(1.5*Lv[q, I]+U*U))): np.add.at(A[:, t_], (q, I), y)
        S = []; 
        for k in range(N+1): d = np.maximum(A[k, 0], 1e-300); u = A[k, 1]/d; T = np.maximum(2/3*(A[k, 2]/d-u*u), 1e-2); S.append(maxw(A[k, 0], u, np.where(A[k, 0] > 0, T, 1.)))
        Jh = Eh = 0.; QE = Z; QN = Z
        for k in range(1, N+1): F, _, J, E = sweep(S[k], loss[k], Ih if k == N else zero, back=lambda J: 0.); n, u, T = moments(F); G[k] = [n, u, np.maximum(T, 1e-2)]; Jh += J; Eh += E; QE = QE+(F[0]*v*v+F[1])@(wv*v); QN = QN+F[0]@(wv*v)
        n0, u0, T0 = G[0]; cc = tau*n0*nuT(T0)
        Fc, _, Jc, Ec = sweep([cc[:, None]*x+y for x, y in zip(shak(n0, u0, T0, qc, pr), S[0])], cc+loss[0], Ic, back=lambda J: (1-zeta)*(J+Jh)); G[0] = list(moments(Fc)); qc = heat(Fc, G[0][1])
        t0 = sum(np.stack([x, x*y, x*(1.5*z+y**2)]) for x, y, z in G); n = t0[0]; T = 2/3*(t0[2]/n-(t0[1]/n)**2); new = np.r_[n, G[0][2]]
        if m is not None and it > 3 and np.abs(new/m-1).max() < tol: break
        m = new
    J = Jc+Jh; QE = QE+(Fc[0]*v*v+Fc[1])@(wv*v); QN = QN+Fc[0]@(wv*v); print('   energy flux left, mid, right:', QE[[0, C//2, -1]].round(4), 'particles', QN[[0, C//2, -1]].round(5)); print("   density shares c, levels:", [round(float((x[0]/n).mean()), 3) for x in G]); return n, t0[1]/n, T, zeta*J/fl.sum(), Ec+Eh-(1-zeta)*J*2, it
'''
i = b.index("}"); runs = eval(sys.argv[7]); b = '"Shakhov": one(2/3), ' + ', '.join('"levels, ratio %g%s": levels(2/3, %g, %s)' % (g, " hh" if q else "", g, bool(q)) for g, q in runs) + b[i:]
exec(compile(a+extra+"\nres = {"+b, "lev", "exec"))
