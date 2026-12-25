# classical momentum-transfer and viscosity cross sections of H2-H2 (spherical Silvera-Goldman potential) against Phelps 1990 table 10 and the DSMC cross section
import numpy as np
from math import pi, sqrt, gamma
Ha, a0, e, kB, mD2 = 27.2114, .529177e-10, 1.602e-19, 1.380649e-23, 6.6904e-27
def V(r):   # r in a0, energy in Hartree; Silvera & Goldman 1978
    x = np.where(r < 1.28*6.5, np.exp(-np.clip((1.28*6.5/r - 1), 0, None)**2), 1.)
    return np.exp(1.713 - 1.5671*r - .00993*r*r) - (12.14/r**6 + 215.2/r**8 + 4813.9/r**10 - 143.1/r**9)*x
print("V well min [K]", (V(np.linspace(5, 9, 400)).min()*Ha*e/kB).round(1), "at", np.linspace(5, 9, 400)[V(np.linspace(5, 9, 400)).argmin()].round(2))
u, w = np.polynomial.legendre.leggauss(200); th = pi/4*(u+1); wt = pi/4*w
rg = np.concatenate([np.linspace(.3, 12, 40000), np.linspace(12.01, 40, 6000)])
def chi(b, E):
    F = 1 - V(rg)/E - (b/rg)**2; i = np.flatnonzero(F < 0); lo = rg[i[-1]] if len(i) else rg[0]; hi = rg[min(i[-1]+1, len(rg)-1)]
    for _ in range(60):
        m = .5*(lo+hi)
        if 1 - V(m)/E - (b/m)**2 < 0: lo = m
        else: hi = m
    r0 = hi; r = r0/np.sin(th)      # r from r0 to inf
    F = 1 - V(r)/E - (b/r)**2; g = b/r0*np.cos(th)/np.sqrt(np.clip(F, 1e-14, None))
    return pi - 2*(wt*g).sum()
def Q(Ecm):
    bm = 14. if Ecm < .2 else 9.; b = (np.arange(400)+.5)/400*bm; c = np.array([chi(x, Ecm/Ha) for x in b]); k = 2*pi*b*bm/400*a0**2
    return (k*(1-np.cos(c))).sum(), (k*np.sin(c)**2).sum()
P = {.1:19.8, .316:16.6, 1:12.5, 3.162:8.25, 10:4.25, 13.34:3.43, 31.6:1.59, 100:.445, 316:.088}
K = 2*4.505e-16; p = 2-2*.69; g0 = 2*sqrt(kB*300/mD2); K0 = 5*kB*300/(8*12.6e-6)*3*sqrt(pi)/(.5*gamma((7+p)/2))
print("E_lab eV | v m/s | Qm SG, Qv SG, Phelps Qm [1e-20 m2] | isotropic equivalent (3/2 Qv) | DSMC maxwell sigma, vhs sigma | K=Q v [1e-16]: Phelps, SG Qm, maxwell | mfp m at n=1e20: Phelps, SG, vhs; bgk")
for E in (.02,.05,.1,.316,1,3.162,10,13.34,31.6,100,316):
    v = sqrt(2*E*e/mD2); qm, qv = Q(E/2); ph = P.get(E, np.nan)
    sm, sv = K/v*1e20, K0*(v/g0)**p/v*1e20
    print("%7.3f %7.0f | %6.2f %6.2f %6.2f | %6.2f | %6.2f %6.2f | %5.2f %5.2f %5.2f | %6.3f %6.3f %6.3f; %6.3f" % (E, v, qm*1e20, qv*1e20, ph, 1.5*qv*1e20, sm, sv, ph*v*1e-4, qm*v*1e16, K*1e16, 1/ph if ph==ph else np.nan, 1/(qm*1e20), 1/sv, v/(4.505e4)))
