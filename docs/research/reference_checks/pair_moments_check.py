"""Moments of a product of a collision of 1 (mass m) with 2 (mass k), Maxwell molecules, isotropic, at fixed s (Bobylev & Gamba 2006): draw and compare. In total over s only (s is not a property of one drawn pair)."""
import numpy as np
r=np.random.default_rng(1); N=4_000_000; m,k=1.,2.; a,b=k/(m+k),m/(m+k)
x=np.stack([r.exponential(1.,N),.5*r.normal(size=N)+.3*r.normal(size=N),r.normal(size=N)],1); x[:,1]+=.4*x[:,0]
y=np.stack([2-.7*r.exponential(1.,N),r.normal(size=N)+1,.3*r.normal(size=N)],1); y[:,1]-=.3*y[:,0]
e=r.normal(size=(N,3)); g=np.sqrt(((x-y)**2).sum(1)); e*=(g/np.sqrt((e**2).sum(1)))[:,None]
z=b*x+a*y+a*e
def f(v):
    u=v.mean(0); c=v-u; C=c.T@c/N; return u,C,(c*(c**2).sum(1)[:,None]).mean(0)
u1,C1,h1=f(x); u2,C2,h2=f(y); D=u1-u2; I=np.eye(3)
raw0=np.zeros(3); raw1=np.zeros((3,3)); raw2=np.zeros(3)
t,w=np.polynomial.legendre.leggauss(6); s_=(t+1)/2; w=w/2
for s,q in zip(s_,w):
    al,be,ga=b-a+2*a*s,4*a*a*s*(1-s),2*a*(1-s)
    u=al*u1+ga*u2; c1,c2=np.trace(C1)/3,np.trace(C2)/3; d1,d2=C1-c1*I,C2-c2*I
    C=(c1*(al**2+be)+c2*(ga**2+be))*I+(al**2-be/2)*d1+(ga**2-be/2)*d2+be*(D@D*I-np.outer(D,D))/2
    h=al*(al**2+be)*h1+ga*(ga**2+be)*h2+3*be*(al*d1-ga*d2)@D
    raw0+=q*u; raw1+=q*(C+np.outer(u,u)); raw2+=q*(h+2*C@u+u*(np.trace(C)+u@u))
C=raw1-np.outer(raw0,raw0); h=raw2-2*C@raw0-raw0*(np.trace(C)+raw0@raw0)
U,Cz,hz=f(z); print(raw0,U); print(C.round(4)); print(Cz.round(4)); print(h,hz)
