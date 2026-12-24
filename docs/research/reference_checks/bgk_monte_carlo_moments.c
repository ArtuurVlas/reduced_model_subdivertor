/* bgk_monte_carlo.c with momentum and energy tallies (mom: time, time*vx, time*vy, time*v^2 per triangle), for noise_bias.py */
#include <math.h>
#include <stdlib.h>
#include <stdint.h>
typedef struct{uint64_t s[4];}R;
static inline uint64_t rl(uint64_t x,int k){return x<<k|x>>(64-k);}
static inline double U(R*r){uint64_t*s=r->s,z=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return((z>>11)+0.5)*0x1p-53;}
static void G(R*r,double*a,double*b){double q=sqrt(-log(U(r))),p=2*M_PI*U(r);*a=q*cos(p);*b=q*sin(p);} /* std 1/sqrt2 */
#define S(a) {double d_=(a),*q_=mom+4*t;q_[0]+=d_;q_[1]+=d_*vx;q_[2]+=d_*vy;q_[3]+=d_*(vx*vx+vy*vy+vz*vz);}
long run(long N,long seed,const double*xy,const int*tri,const int*nb,const int*et,const int*el,long B,const double*cum,const double*zeta,const double*nu,const double*ux,const double*uy,const double*T,double*absd,double*mom){
 long coll=0;
#pragma omp parallel reduction(+:coll)
 {
#pragma omp for schedule(static)
 for(long b=0;b<64;b++){R r;uint64_t z=seed*1000003ull+b;for(int i=0;i<4;i++){z+=0x9e3779b97f4a7c15ull;uint64_t y=z;y=(y^y>>30)*0xbf58476d1ce4e5b9ull;y=(y^y>>27)*0x94d049bb133111ebull;r.s[i]=y^y>>31;}
  for(long i=0;i<N/64;i++){
   double u=U(&r);long lo=0,hi=B-1;while(lo<hi){long m=(lo+hi)/2;if(cum[m]>u)hi=m;else lo=m+1;}
   long e=lo;
   int fresh=1;double px=0,py=0,vx=0,vy=0,vz=0;int t=0,l=0;
   for(;;){
    if(fresh){t=et[e];l=el[e];const double*a=xy+2*tri[3*t+l],*c=xy+2*tri[3*t+(l+1)%3];
      if(fresh==1){double s=U(&r);px=a[0]+s*(c[0]-a[0]);py=a[1]+s*(c[1]-a[1]);}
      double tx=c[0]-a[0],ty=c[1]-a[1],L=hypot(tx,ty);tx/=L;ty/=L;double vn=sqrt(-log(U(&r))),vt;G(&r,&vt,&vz);vx=-ty*vn+tx*vt;vy=tx*vn+ty*vt;fresh=0;}
    double w=hypot(vx,vy),ex=vx/w,ey=vy/w,best=1e30;int k=-1;
    for(int i=0;i<3;i++){if(i==l)continue;const double*a=xy+2*tri[3*t+i],*c=xy+2*tri[3*t+(i+1)%3];double nx=c[1]-a[1],ny=-(c[0]-a[0]),d=ex*nx+ey*ny;if(d>0){double s=((a[0]-px)*nx+(a[1]-py)*ny)/d;if(s<best){best=s;k=i;}}}
    if(k<0){break;}
    if(best<0)best=0;
    double s=nu[t]>0?-log(U(&r))*w/nu[t]:1e30;
    if(s<best){
      S(s/w);
      px+=s*ex;py+=s*ey;double q=sqrt(T[t]),a,b2;G(&r,&a,&b2);vx=ux[t]+q*a;vy=uy[t]+q*b2;l=-1;coll++;continue;}
    S(best/w);
    px+=best*ex;py+=best*ey;int n=nb[3*t+k];
    if(n<0){e=-1-n;

      if(U(&r)<zeta[e]){
#pragma omp atomic
        absd[e]+=1;
        break;}
      fresh=2;continue;}
    int p=tri[3*t+k];l=-1;for(int i=0;i<3;i++)if(tri[3*n+(i+1)%3]==p)l=i;t=n;}
  }}
 }
 return coll;}
