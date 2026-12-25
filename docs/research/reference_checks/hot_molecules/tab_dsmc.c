/* Standard DSMC (Bird): molecules on the solver's triangles, binary collisions between molecules of one cell, isotropic scattering.
   Collision rate of a pair K(g) = K0 (g/g0)^p: p = 0 Maxwell molecules (viscosity ~ T), p = 2 - 2 omega for the VHS model. See audit_dsmc.py. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static uint64_t s0, s1;
static inline double U(void) { uint64_t a = s0, b = s1; s0 = b; a ^= a << 23; s1 = a ^ b ^ (a >> 17) ^ (b >> 26); return ((s1 + b) >> 11) * 0x1.0p-53 + 0x1.0p-54; }
static inline double G(void) { return sqrt(-log(U())) * cos(6.283185307179586 * U()); }   /* standard deviation 1/sqrt(2): times sqrt(2kT/m) */
static double KT[2000];   /* K(g) on a grid of ln E_lab[eV] from ln 0.001 to ln 1000 */
#define KMAX 2.2e-15
static void table(void) {
#ifdef PHELPS
  double E[]={.001,.02,.05,.1,.316,1,3.162,10,13.34,31.6,100,1000}, Q[]={120,41.67,28.89,24.64,19.54,15.02,8.25,4.25,3.43,1.59,.445,.0114};
#else
  double E[]={.001,.02,.05,.1,.316,1,3.162,10,13.34,31.6,100,1000}, Q[]={120,41.67,28.89,24.64,19.54,15.02,10.97,7.41,6.58,4.24,1.77,.2};
#endif
  int n=12; for (int i=0;i<2000;i++){ double l=log(.001)+i*log(1e6)/1999.; int k=0; while(k<n-2&&log(E[k+1])<l)k++; double t=(l-log(E[k]))/(log(E[k+1])-log(E[k])); KT[i]=1e-20*exp(log(Q[k])+t*(log(Q[k+1])-log(Q[k])))*sqrt(2*exp(l)*1.602177e-19/6.6889e-27); } }
static inline double Kg(double g){ double l=(log(.5*6.6889e-27*g*g/1.602177e-19)-log(.001))/log(1e6)*1999.; int i=l<0?0:l>1999?1999:(int)l; return KT[i]; }
typedef struct { double x, y, vx, vy, vz; int c, dead; } P;
long run(long seed, long steps, long skip, double dt, double Wt, long K, const double *xy, const int *tri, const int *nb, const double *area,
         long B, const double *p0, const double *p1, const double *nor, const int *pcell, const double *zeta, const double *vwall,
         long Q, const int *qpanel, const double *qrate, const double *qvb, const double *qdrift, double K0, double g0, double p, double gmax,
         long batches, double *absorbed, double *energy, double *mom, double *info, long cap)
{
    table(); s0 = 88172645463325252ULL + 7919 * seed; s1 = 362436069ULL * (seed + 3); for (int i = 0; i < 50; i++) U();
    P *a = malloc(cap * sizeof(P)); long N = 0; int *start = malloc((K + 1) * sizeof(int)), *at = malloc(K * sizeof(int)), *idx = malloc(cap * sizeof(int)); double *carry = malloc(Q * sizeof(double)), *cc = calloc(K, sizeof(double)); for (long q = 0; q < Q; q++) carry[q] = U();
    double pairs = 0, clipped = 0, Nsum = 0;
    for (long st = 0; st < steps; st++) {
        long bt = st < skip ? -1 : (st - skip) * batches / (steps - skip); long old = N;
        for (long q = 0; q < Q; q++) {
            carry[q] += qrate[q] * dt / Wt; long k = (long)carry[q]; carry[q] -= k; int b = qpanel[q]; double nx = nor[2 * b], ny = nor[2 * b + 1], vb = qvb[q];
            double un = qdrift[3 * q] * nx + qdrift[3 * q + 1] * ny, ut = -qdrift[3 * q] * ny + qdrift[3 * q + 1] * nx, vs = .5 * (un + sqrt(un * un + 2 * vb * vb)), fm = vs * exp(-(vs - un) * (vs - un) / vb / vb), lo = un - 4.5 * vb > 0 ? un - 4.5 * vb : 0, hi = (un > 0 ? un : 0) + 4.5 * vb;
            for (; k > 0; k--) { if (N >= cap) return -1;
                double r = U(), v; do v = lo + (hi - lo) * U(); while (U() * fm > v * exp(-(v - un) * (v - un) / vb / vb)); double t = ut + vb * G();
                P *z = a + N++; z->x = p0[2 * b] + r * (p1[2 * b] - p0[2 * b]); z->y = p0[2 * b + 1] + r * (p1[2 * b + 1] - p0[2 * b + 1]); z->vx = v * nx - t * ny; z->vy = v * ny + t * nx; z->vz = qdrift[3 * q + 2] + vb * G(); z->c = pcell[b]; z->dead = 0; }
        }
        for (long i = 0; i < N; i++) { P *z = a + i; double left = i < old ? dt : dt * U();
            for (int hop = 0; hop < 100000; hop++) { const int *v = tri + 3 * z->c; double best = 1e300; int e = -1;
                for (int k = 0; k < 3; k++) { const double *q = xy + 2 * v[k], *r = xy + 2 * v[(k + 1) % 3]; double Nx = r[1] - q[1], Ny = q[0] - r[0], w = z->vx * Nx + z->vy * Ny; if (w <= 0) continue; double t = ((q[0] - z->x) * Nx + (q[1] - z->y) * Ny) / w; if (t < best) { best = t; e = k; } }
                if (best < 0) best = 0;
                if (e < 0 || best >= left) { z->x += z->vx * left; z->y += z->vy * left; break; }
                z->x += z->vx * best; z->y += z->vy * best; left -= best; int m = nb[3 * z->c + e]; if (m >= 0) { z->c = m; continue; }
                int b = -1 - m; if (U() < zeta[b]) { if (bt >= 0) { absorbed[bt * B + b] += 1; energy[b] += z->vx * z->vx + z->vy * z->vy + z->vz * z->vz; } z->dead = 1; break; }
                double vb = vwall[b], vn = vb * sqrt(-log(U())), t = vb * G(); z->vx = vn * nor[2 * b] - t * nor[2 * b + 1]; z->vy = vn * nor[2 * b + 1] + t * nor[2 * b]; z->vz = vb * G(); } }
        for (long i = 0; i < N;) if (a[i].dead) a[i] = a[--N]; else i++;
        memset(start, 0, (K + 1) * sizeof(int)); for (long i = 0; i < N; i++) start[a[i].c + 1]++; for (long c = 0; c < K; c++) start[c + 1] += start[c];
        memcpy(at, start, K * sizeof(int)); for (long i = 0; i < N; i++) idx[at[a[i].c]++] = (int)i;
        double Km = KMAX;
        for (long c = 0; c < K; c++) { long n = start[c + 1] - start[c]; const int *id = idx + start[c];
            if (bt >= 0) for (long i = 0; i < n; i++) { const P *z = a + id[i]; double *m = mom + 5 * c; m[0] += 1; m[1] += z->vx; m[2] += z->vy; m[3] += z->vx * z->vx + z->vy * z->vy + z->vz * z->vz; }
            if (n < 2 || K0 == 0) continue; cc[c] += .5 * n * (n - 1) * Wt * Km * dt / area[c]; long k = (long)cc[c]; cc[c] -= k;
            for (; k > 0; k--) { long i = (long)(U() * n), j = (long)(U() * (n - 1)); if (j >= i) j++; P *A = a + id[i], *C = a + id[j]; double dx = A->vx - C->vx, dy = A->vy - C->vy, dz = A->vz - C->vz, g = sqrt(dx * dx + dy * dy + dz * dz);
                if (p != 0) { double kk = Kg(g); if (kk > KMAX) clipped++; if (U() * KMAX > kk) continue; } pairs++;
                double ct = 2 * U() - 1, sn = sqrt(1 - ct * ct), f = 6.283185307179586 * U(), hx = .5 * g * ct, hy = .5 * g * sn * cos(f), hz = .5 * g * sn * sin(f), mx = .5 * (A->vx + C->vx), my = .5 * (A->vy + C->vy), mz = .5 * (A->vz + C->vz);
                A->vx = mx + hx; A->vy = my + hy; A->vz = mz + hz; C->vx = mx - hx; C->vy = my - hy; C->vz = mz - hz; } }
        if (bt >= 0) Nsum += N;
    }
    info[0] = Nsum / (steps - skip); info[1] = pairs; info[2] = clipped; free(a); free(start); free(at); free(idx); free(carry); free(cc); return N;
}
