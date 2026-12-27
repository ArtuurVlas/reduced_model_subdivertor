/* Upwind sweep of a linear discontinuous Galerkin discretisation on triangles, for a gas with full velocities (see collisions/atoms.py).
   Transport as in dgsweep.c, but one distribution f per velocity instead of the two reduced ones. */
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* J velocities per direction: c (J) speed in the plane, v2 (J) square of the whole speed, q (J) weight in int d3v (both signs of v_z, one direction).
   sig (K): collisions per length at unit speed. Where they end, two Gaussians: src (K,3,8), per corner, density, then of the gas's own collisions velocity (2), temperature tensor
   (xx, xy, yy, zz) and share of sig; other (K,9), per triangle, the last seven of the collisions with the other gas (density as src),
   and the mean of C C^2 after them, C relative to their velocity (2). sig NULL: no collisions.
   plate, through: as in dgsweep.c. gout: at a plate only what is stopped there.
   gin (B,ND,J): coming in through or from a panel; gout (same): mean of what arrives there. mom (K,3,9): int (1, vx, vy, v2, vx vx, vx vy, vy vy, v2 vx, v2 vy) f. */
void atom_sweep(long K, long B, long ND, long J, const double *xy, const int *tri, const int *nb, const int *ord, const double *ex, const double *ey,
                const double *c, const double *v2, const double *q, const double *sig, const double *src, const double *other, const double *gin, double *gout, double *mom, const int *plate, const double *through)
{
    memset(mom, 0, 27 * K * sizeof(double)); memset(gout, 0, B * ND * J * sizeof(double));
    const double pi32 = pow(M_PI, -1.5);
#pragma omp parallel
    {
        double *f = malloc(3 * K * J * sizeof(double)), *m = calloc(27 * K, sizeof(double)), *r = malloc(3 * J * sizeof(double)), *M = malloc(3 * J * sizeof(double)), *X = malloc(J * sizeof(double));
#pragma omp for schedule(dynamic, 1)
        for (long d = 0; d < ND; d++) for (long o = 0; o < K; o++) {
            long t = ord[d * K + o]; const int *v = tri + 3 * t; double F[3], L[3][3];
            const double *a = xy + 2 * v[0], *b = xy + 2 * v[1], *e = xy + 2 * v[2], A = 0.5 * ((b[0] - a[0]) * (e[1] - a[1]) - (b[1] - a[1]) * (e[0] - a[0]));
            for (int i = 0; i < 3; i++) { const double *p = xy + 2 * v[i], *u = xy + 2 * v[(i + 1) % 3]; F[i] = (ex[d] * (u[1] - p[1]) - ey[d] * (u[0] - p[0])) / 6; }
            for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) L[i][j] = F[(i + 1) % 3];
            memset(r, 0, 3 * J * sizeof(double));
            for (int k = 0; k < 3; k++) {
                int u = (k + 1) % 3, nn = nb[3 * t + k]; double G = F[k], *rp = r + k * J, *ru = r + u * J;
                if (G > 0) { L[k][k] += 2 * G; L[u][u] += 2 * G; L[k][u] += G; L[u][k] += G; continue; }
                long own = plate ? plate[3 * t + k] : -1;
                if (nn < 0 || own >= 0) { const double *y = gin + ((nn < 0 ? -1L - nn : own) * ND + d) * J; for (long s = 0; s < J; s++) { rp[s] -= 3 * G * y[s]; ru[s] -= 3 * G * y[s]; } if (nn < 0) continue; G *= through[2 * own]; }
                int np = 0, nu = 0; for (int i = 0; i < 3; i++) { if (tri[3 * nn + i] == v[k]) np = i; if (tri[3 * nn + i] == v[u]) nu = i; }
                const double *fp = f + (3L * nn + np) * J, *fu = f + (3L * nn + nu) * J;
#pragma omp simd
                for (long s = 0; s < J; s++) { rp[s] -= G * (2 * fp[s] + fu[s]); ru[s] -= G * (fp[s] + 2 * fu[s]); }
            }
            double *f0 = f + 3 * t * J;
            if (sig && sig[t] > 0) {
                /* Gaussian k exp(-(e2 c^2 - 2 e1 c + e0) - bz (v2 - c^2)) from (ux, uy, xx, xy, yy, zz, share); the tensor is that of a gas at T: T on the diagonal */
#define GAUSS(z) double det = z[2] * z[4] - z[3] * z[3], ax = z[4] / det, ay = -z[3] / det, az = z[2] / det, bz = 1 / z[5], X_ = ax * z[0] + ay * z[1], Y_ = ay * z[0] + az * z[1], \
                    e2 = ax * ex[d] * ex[d] + 2 * ay * ex[d] * ey[d] + az * ey[d] * ey[d] - bz, e1 = 2 * (X_ * ex[d] + Y_ * ey[d]), e0 = X_ * z[0] + Y_ * z[1], k0 = z[6] * pi32 / sqrt(det * z[5]);
                { const double *z = other + 9 * t; GAUSS(z)
                if (z[6] > 0) {
#pragma omp simd
                    for (long s = 0; s < J; s++) X[s] = k0 * exp(c[s] * (e1 - e2 * c[s]) - bz * v2[s] - e0);
                } else memset(X, 0, J * sizeof(double));
                if (z[6] > 0 && (z[7] != 0 || z[8] != 0)) {      /* heat flux, as in the Shakhov model: 1 + 4/5 Q C / T^2 (C^2 / T - 5/2), times the Maxwellian */
                    double ib = 3 / (z[2] + z[4] + z[5]), y = ex[d] * z[0] + ey[d] * z[1], u2 = z[0] * z[0] + z[1] * z[1], qe = ex[d] * z[7] + ey[d] * z[8], qu = z[0] * z[7] + z[1] * z[8], k2 = .8 * ib * ib * z[6] * pi32 * ib * sqrt(ib);
#pragma omp simd
                    for (long s = 0; s < J; s++) { double C2 = ib * (v2[s] - 2 * y * c[s] + u2); X[s] += k2 * (c[s] * qe - qu) * (C2 - 2.5) * exp(-C2); }
                } }
                for (int i = 0; i < 3; i++) {
                    const double *z = src + 8 * (3 * t + i) + 1; double n = z[-1], *Mi = M + i * J;
                    if (z[6] > 0) { GAUSS(z)
#pragma omp simd
                        for (long s = 0; s < J; s++) Mi[s] = n * (X[s] + k0 * exp(c[s] * (e1 - e2 * c[s]) - bz * v2[s] - e0));
                    } else for (long s = 0; s < J; s++) Mi[s] = n * X[s];
                }
#pragma omp simd
                for (long s = 0; s < J; s++) {
                    double z = sig[t] / c[s] * A / 12;
                    double a00 = L[0][0] + 2 * z, a01 = L[0][1] + z, a02 = L[0][2] + z, a10 = L[1][0] + z, a11 = L[1][1] + 2 * z, a12 = L[1][2] + z, a20 = L[2][0] + z, a21 = L[2][1] + z, a22 = L[2][2] + 2 * z;
                    double c00 = a11 * a22 - a12 * a21, c01 = a12 * a20 - a10 * a22, c02 = a10 * a21 - a11 * a20, D = 1 / (a00 * c00 + a01 * c01 + a02 * c02);
                    double c10 = a02 * a21 - a01 * a22, c11 = a00 * a22 - a02 * a20, c12 = a01 * a20 - a00 * a21, c20 = a01 * a12 - a02 * a11, c21 = a02 * a10 - a00 * a12, c22 = a00 * a11 - a01 * a10;
                    double S = M[s] + M[J + s] + M[2 * J + s], x0 = r[s] + z * (S + M[s]), x1 = r[J + s] + z * (S + M[J + s]), x2 = r[2 * J + s] + z * (S + M[2 * J + s]);
                    f0[s] = D * (c00 * x0 + c10 * x1 + c20 * x2); f0[J + s] = D * (c01 * x0 + c11 * x1 + c21 * x2); f0[2 * J + s] = D * (c02 * x0 + c12 * x1 + c22 * x2);
                }
            } else {
                double c00 = L[1][1] * L[2][2] - L[1][2] * L[2][1], c01 = L[1][2] * L[2][0] - L[1][0] * L[2][2], c02 = L[1][0] * L[2][1] - L[1][1] * L[2][0], D = 1 / (L[0][0] * c00 + L[0][1] * c01 + L[0][2] * c02);
                double c10 = L[0][2] * L[2][1] - L[0][1] * L[2][2], c11 = L[0][0] * L[2][2] - L[0][2] * L[2][0], c12 = L[0][1] * L[2][0] - L[0][0] * L[2][1], c20 = L[0][1] * L[1][2] - L[0][2] * L[1][1], c21 = L[0][2] * L[1][0] - L[0][0] * L[1][2], c22 = L[0][0] * L[1][1] - L[0][1] * L[1][0];
#pragma omp simd
                for (long s = 0; s < J; s++) { double x0 = r[s], x1 = r[J + s], x2 = r[2 * J + s];
                    f0[s] = D * (c00 * x0 + c10 * x1 + c20 * x2); f0[J + s] = D * (c01 * x0 + c11 * x1 + c21 * x2); f0[2 * J + s] = D * (c02 * x0 + c12 * x1 + c22 * x2); }
            }
            for (int i = 0; i < 3; i++) {
                const double *y = f0 + i * J; double s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0, *mi = m + 9 * (3 * t + i);
#pragma omp simd reduction(+ : s0, s1, s2, s3, s4)
                for (long s = 0; s < J; s++) { double w = q[s] * y[s]; s0 += w; s1 += w * c[s]; s2 += w * v2[s]; s3 += w * c[s] * c[s]; s4 += w * v2[s] * c[s]; }
                mi[0] += s0; mi[1] += ex[d] * s1; mi[2] += ey[d] * s1; mi[3] += s2; mi[4] += ex[d] * ex[d] * s3; mi[5] += ex[d] * ey[d] * s3; mi[6] += ey[d] * ey[d] * s3; mi[7] += ex[d] * s4; mi[8] += ey[d] * s4;
            }
            for (int k = 0; k < 3; k++) if ((nb[3 * t + k] < 0 || (plate && plate[3 * t + k] >= 0)) && F[k] > 0) { int wall = nb[3 * t + k] < 0; long b_ = wall ? -1L - nb[3 * t + k] : plate[3 * t + k]; double *y = gout + (b_ * ND + d) * J, *p = f0 + k * J, *u = f0 + (k + 1) % 3 * J; for (long s = 0; s < J; s++) y[s] = .5 * (p[s] + u[s]); if (!wall) for (long s = 0; s < J; s++) y[s] *= 1 - through[2 * b_ + 1]; }
        }
#pragma omp critical
        for (long i = 0; i < 27 * K; i++) mom[i] += m[i];
        free(f); free(m); free(r); free(M); free(X);
    }
}
