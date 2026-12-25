/* 1D slab DSMC. Units: v0 = sqrt(2 k T0/m), length L = 1, density n0 = 1. Left: open, emits Maxwellians, absorbs all. Right: absorbs share zeta, reflects at T0.
   Isotropic scattering, pair rate K(g) from a table in ln g (constant = Maxwell molecules). */
#include <math.h>
#include <stdlib.h>
#include <stdint.h>
static uint64_t s0,s1; static inline double U(void){uint64_t a=s0,b=s1;s0=b;a^=a<<23;s1=a^b^(a>>17)^(b>>26);return ((s1+b)>>11)*0x1.0p-53+0x1.0p-54;}
static inline double G(void){return sqrt(-log(U()))*cos(6.283185307179586*U());}
typedef struct{double x,u,v,w;int c;}P;
long run(long seed,long steps,long skip,double dt,double Wt,long C,long S,const double*nin,const double*Tin,double zeta,long nt,double lg0,double dlg,const double*Kt,double Kmax,long cap,double*mom,double*out,double*spec,long nb,long batches){
 s0=88172645463325252ULL+7919*seed;s1=362436069ULL*(seed+3);for(int i=0;i<50;i++)U();
 P*a=malloc(cap*sizeof(P));long N=0;int*st=malloc((C+1)*sizeof(int)),*at=malloc(C*sizeof(int)),*id=malloc(cap*sizeof(int));double*cc=calloc(C,8),carry[8]={0};for(long c=0;c<C;c++)cc[c]=U();
 for(long t=0;t<steps;t++){ long bt=t<skip?-1:(t-skip)*batches/(steps-skip); long old=N;
  for(long s=0;s<S;s++){double vb=sqrt(Tin[s]);carry[s]+=nin[s]*vb/(2*sqrt(M_PI))*dt/Wt;long k=(long)carry[s];carry[s]-=k;for(;k>0;k--){if(N>=cap)return -1;P*z=a+N++;z->x=0;z->u=vb*sqrt(-log(U()));z->v=vb*G();z->w=vb*G();}}
  for(long i=0;i<N;i++){P*z=a+i;double left=i<old?dt:dt*U();
   while(1){ double x=z->x+z->u*left; if(x<0){z->c=-1;if(bt>=0){out[bt*4+1]+=1;}break;} if(x<1){z->x=x;z->c=(int)(x*C);break;}
    left-=(1-z->x)/z->u;z->x=1; double e=z->u*z->u+z->v*z->v+z->w*z->w; if(bt>=0){out[bt*4+2]+=e;out[bt*4+3]+=1;} if(U()<zeta){z->c=-1;if(bt>=0)out[bt*4]+=1;break;}
    z->u=-sqrt(-log(U()));z->v=G();z->w=G();if(bt>=0)out[bt*4+2]-=z->u*z->u+z->v*z->v+z->w*z->w; }}
  for(long i=0;i<N;)if(a[i].c<0)a[i]=a[--N];else i++;
  for(long c=0;c<=C;c++)st[c]=0;for(long i=0;i<N;i++)st[a[i].c+1]++;for(long c=0;c<C;c++)st[c+1]+=st[c];for(long c=0;c<C;c++)at[c]=st[c];for(long i=0;i<N;i++)id[at[a[i].c]++]=i;
  for(long c=0;c<C;c++){long n=st[c+1]-st[c];const int*q=id+st[c];
   if(bt>=0)for(long i=0;i<n;i++){P*z=a+q[i];double e=z->u*z->u+z->v*z->v+z->w*z->w,*m=mom+4*c;m[0]+=1;m[1]+=z->u;m[2]+=e;m[3]+=sqrt(e);long b=(long)((.5*log(e+1e-300)+3)*10);if(b>=0&&b<nb)spec[b]+=1;}
   if(n<2||Kmax==0)continue;cc[c]+=.5*n*(n-1)*Wt*C*Kmax*dt;long k=(long)cc[c];cc[c]-=k;
   for(;k>0;k--){long i=(long)(U()*n),j=(long)(U()*(n-1));if(j>=i)j++;P*A=a+q[i],*B=a+q[j];double x=A->u-B->u,y=A->v-B->v,z=A->w-B->w,g=sqrt(x*x+y*y+z*z);
    double r=(log(g+1e-300)-lg0)/dlg;long m=r<0?0:r>nt-2?nt-2:(long)r;r-=m;r=r<0?0:r>1?1:r;if(U()*Kmax>Kt[m]+r*(Kt[m+1]-Kt[m]))continue;
    double ct=2*U()-1,sn=sqrt(1-ct*ct),f=6.283185307179586*U(),h=.5*g*ct,l=.5*g*sn*cos(f),o=.5*g*sn*sin(f),mu=.5*(A->u+B->u),mv=.5*(A->v+B->v),mw=.5*(A->w+B->w);
    A->u=mu+h;A->v=mv+l;A->w=mw+o;B->u=mu-h;B->v=mv-l;B->w=mw-o;}}
 }
 free(a);free(st);free(at);free(id);free(cc);return N;}
