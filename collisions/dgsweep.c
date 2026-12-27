/* Upwind sweep of a linear discontinuous Galerkin discretisation on triangles (see collisions/dvm.py). */
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Order of the cells per direction: every cell after its upwind neighbours. ord (ND, K). Returns 0, or -1 for a cycle. */
int order(long K, long ND, const double *xy, const int *tri, const int *nb, const double *ex, const double *ey, int *ord)
{
    int bad = 0;
#pragma omp parallel for reduction(+ : bad)
    for (long d = 0; d < ND; d++) {
        int *deg = calloc(K, sizeof(int)), *o = ord + d * K; long n = 0;
#define FLOW(t, i) (ex[d] * (xy[2 * tri[3 * (t) + ((i) + 1) % 3] + 1] - xy[2 * tri[3 * (t) + (i)] + 1]) - ey[d] * (xy[2 * tri[3 * (t) + ((i) + 1) % 3]] - xy[2 * tri[3 * (t) + (i)]]))
        for (long t = 0; t < K; t++) for (int i = 0; i < 3; i++) { int m = nb[3 * t + i]; if (m >= 0 && FLOW(t, i) > 0) deg[m]++; }
        for (long t = 0; t < K; t++) if (!deg[t]) o[n++] = (int)t;
        for (long r = 0; r < n; r++) for (int i = 0; i < 3; i++) { long t = o[r]; int m = nb[3 * t + i]; if (m >= 0 && FLOW(t, i) > 0 && --deg[m] == 0) o[n++] = m; }
        if (n != K) bad++;
        free(deg);
    }
    return bad ? -1 : 0;
}

/* src, mom (K,3,6): n, n ux, n uy, n theta, Qx, Qy per cell corner; Q = int C C^2 f, C relative to the flow (twice the heat flux),
   only with full. pr: Prandtl number of the Shakhov model, 1 = BGK. sig (K): nu / v0 [1/m]. em (B): emitted flux as the density
   of gas at T0 that gives it; shape (B,S,2): g and h of the emitted gas for em = 1 (depends on the wall temperature). gin (B,ND,S,2) or NULL: gas coming in from outside (g, h); gout (same) or NULL: mean g, h leaving per panel.
   plate (K,3), through (B,2), or NULL: panel on this side of an edge that is part of a plate, else -1; share that comes in from the other side of it, and share of what arrives that goes on.
   arr, gout: at a plate only what is stopped there.
   load (ND,K,3,2,S) or NULL: an extra source, already integrated over the triangle with the hat function of the corner and divided by c.
   ends (B,ND,2,2,S) or NULL: more gas coming in, linear along the panel, given at its start and end (2) as g and h (2).
   arr, arrE (B): arriving particle and energy flux per length. w: weight of a direction. */
void dg_sweep(long K, long B, long ND, long S, const double *xy, const int *tri, const int *nb, const int *ord,
              const double *ex, const double *ey, double w, const double *c, const double *q, const double *sig,
              const double *src, const double *em, const double *shape, long full, double pr, const double *gin, double *gout, double *mom, double *arr, double *arrE, double ref, const double *mix, const double *other, const double *stress, double *stressout, const double *gain, const double *aniso, const int *plate, const double *through,
              const double *load, const double *ends)
{
    double *tot = calloc(27 * K, sizeof(double));
    memset(mom, 0, 18 * K * sizeof(double)); memset(arr, 0, B * sizeof(double)); memset(arrE, 0, B * sizeof(double));
#pragma omp parallel
    {
        double *g = malloc(3 * K * S * sizeof(double)), *h = malloc(3 * K * S * sizeof(double));
        double *m = calloc(27 * K, sizeof(double)), *ar = calloc(B, sizeof(double)), *aE = calloc(B, sizeof(double));
#pragma omp for schedule(dynamic, 1)
        for (long d = 0; d < ND; d++) for (long r = 0; r < K; r++) {
            long t = ord[d * K + r]; const int *v = tri + 3 * t; double f[3], L[3][3], rg[3][64], rh[3][64];
            const double *a = xy + 2 * v[0], *b = xy + 2 * v[1], *e = xy + 2 * v[2];
            double A = 0.5 * ((b[0] - a[0]) * (e[1] - a[1]) - (b[1] - a[1]) * (e[0] - a[0]));
            for (int i = 0; i < 3; i++) f[i] = FLOW(t, i);
            for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) L[i][j] = f[(i + 1) % 3] / 6;
            memset(rg, 0, sizeof rg); memset(rh, 0, sizeof rh);
            for (int k = 0; k < 3; k++) {
                int p = k, u = (k + 1) % 3; double F = f[k] / 6; int nn = nb[3 * t + k];
                if (f[k] > 0) { L[p][p] += 2 * F; L[u][u] += 2 * F; L[p][u] += F; L[u][p] += F; continue; }
                long own = plate ? plate[3 * t + k] : -1;
                if (nn < 0 || own >= 0) { long b_ = nn < 0 ? -1L - nn : own; double x = -3 * F * em[b_]; const double *y = shape + 2 * b_ * S; for (long s = 0; s < S; s++) { rg[p][s] += x * y[2 * s]; rg[u][s] += x * y[2 * s]; rh[p][s] += x * y[2 * s + 1]; rh[u][s] += x * y[2 * s + 1]; }
                    if (gin) for (long s = 0; s < S; s++) { const double *y = gin + 2 * ((b_ * ND + d) * S + s); rg[p][s] -= 3 * F * y[0]; rg[u][s] -= 3 * F * y[0]; rh[p][s] -= 3 * F * y[1]; rh[u][s] -= 3 * F * y[1]; }
                    if (ends) { const double *y = ends + 4 * (b_ * ND + d) * S; for (long s = 0; s < S; s++) { rg[p][s] -= F * (2 * y[s] + y[2 * S + s]); rg[u][s] -= F * (y[s] + 2 * y[2 * S + s]); rh[p][s] -= F * (2 * y[S + s] + y[3 * S + s]); rh[u][s] -= F * (y[S + s] + 2 * y[3 * S + s]); } }
                    if (nn < 0) continue;
                    F *= through[2 * own]; }
                int np = 0, nu = 0; for (int i = 0; i < 3; i++) { if (tri[3 * nn + i] == v[p]) np = i; if (tri[3 * nn + i] == v[u]) nu = i; }
                const double *gp = g + (3L * nn + np) * S, *gu = g + (3L * nn + nu) * S, *hp = h + (3L * nn + np) * S, *hu = h + (3L * nn + nu) * S;
#pragma omp simd
                for (long s = 0; s < S; s++) {
                    rg[p][s] -= F * (2 * gp[s] + gu[s]); rg[u][s] -= F * (gp[s] + 2 * gu[s]);
                    rh[p][s] -= F * (2 * hp[s] + hu[s]); rh[u][s] -= F * (hp[s] + 2 * hu[s]);
                }
            }
            if (load) for (int i = 0; i < 3; i++) { const double *y = load + 2 * (3 * (d * K + t) + i) * S; for (long s = 0; s < S; s++) { rg[i][s] += y[s]; rh[i][s] += y[S + s]; } }
            double Mg[3][64], Mh[3][64];
            for (int i = 0; i < 3; i++) {
                const double *x = src + 18 * t + 6 * i;
                if (full) {
                    double n0 = x[0], ux = x[1] / n0, uy = x[2] / n0, T = 1 + x[3] / n0 - (ux * ux + uy * uy) / 1.5, bb = 1 / T;
                    double y = ex[d] * ux + ey[d] * uy, pre = n0 * bb, uu = bb * (ux * ux + uy * uy);      /* one exponent: two factors give 0 * inf in fast, cold gas */
#pragma omp simd
                    for (long s = 0; s < S; s++) { Mg[i][s] = pre * exp((ref - bb) * c[s] * c[s] + 2 * bb * y * c[s] - uu); Mh[i][s] = .5 * T * Mg[i][s]; }
                    if (stress) {           /* ES-BGK (Holway): Gaussian with the tensor T/Pr + (1 - 1/Pr) stress/n, always positive. stress (K,3,3): int c_x^2, c_x c_y, c_y^2 */
                        const double *z = stress + 9 * t + 3 * i; double b_ = 1 - 1 / pr, a_ = T / pr, xx = 2 * (z[0] / n0 - ux * ux), xy_ = 2 * (z[1] / n0 - ux * uy), yy = 2 * (z[2] / n0 - uy * uy);
                        double Lx = a_ + b_ * xx, Lxy = b_ * xy_, Ly = a_ + b_ * yy, Lz = a_ + b_ * (3 * T - xx - yy), det = Lx * Ly - Lxy * Lxy;
                        if (Lx > 0.01 * T && Ly > 0.01 * T && Lz > 0.01 * T && det > 1e-4 * T * T) {        /* otherwise (corner without a sensible stress) the Maxwellian from above */
                            double A_ = Ly / det, B_ = -Lxy / det, C_ = Lx / det, p_ = n0 / sqrt(det);
#pragma omp simd
                            for (long s = 0; s < S; s++) { double X = c[s] * ex[d] - ux, Y = c[s] * ey[d] - uy; Mg[i][s] = p_ * exp(ref * c[s] * c[s] - (A_ * X * X + 2 * B_ * X * Y + C_ * Y * Y)); Mh[i][s] = .5 * Lz * Mg[i][s]; }
                        }
                        if (pr > 1e6 && (x[4] != 0 || x[5] != 0)) {      /* a given source (collisions/groups.py): Gaussian with this tensor plus this heat flux, as in the Shakhov model */
                            double m0 = pre * .8 * bb * bb / n0, qe = ex[d] * x[4] + ey[d] * x[5], qu = ux * x[4] + uy * x[5], u2 = ux * ux + uy * uy;
#pragma omp simd
                            for (long s = 0; s < S; s++) { double C2 = (c[s] * c[s] - 2 * c[s] * y + u2) * bb, M = m0 * (c[s] * qe - qu) * exp(ref * c[s] * c[s] - C2); Mg[i][s] += M * (C2 - 2); Mh[i][s] += .5 * T * M * (C2 - 1); }
                        }
                    } else if (pr != 1) {
                        double aS = .8 * (1 - pr) * bb * bb / n0, qe = ex[d] * x[4] + ey[d] * x[5], qu = ux * x[4] + uy * x[5], u2 = ux * ux + uy * uy;
#pragma omp simd
                        for (long s = 0; s < S; s++) {
                            double qc = aS * (c[s] * qe - qu), C2 = (c[s] * c[s] - 2 * c[s] * y + u2) * bb;
                            Mg[i][s] *= 1 + qc * (C2 - 2); Mh[i][s] *= 1 + qc * (C2 - 1);
                        }
                    }
                } else {
                    double y = 2 * (ex[d] * x[1] + ey[d] * x[2]);
                    for (long s = 0; s < S; s++) { Mg[i][s] = x[0] + y * c[s] + (c[s] * c[s] - 1) * x[3]; Mh[i][s] = .5 * (x[0] + y * c[s] + c[s] * c[s] * x[3]); }
                }
            }
            if (mix && (gain || mix[t] > 0)) {        /* a share mix of the collisions is with another gas and ends in the Maxwellian with the velocity and temperature in other, same density; with gain: of density gain (per cell); with aniso (K,5: tensor xx, xy, yy in units of T, heat flux x, y as Q per molecule): a Gaussian with that temperature tensor and heat flux */
                double ux = other[3 * t], uy = other[3 * t + 1], T = other[3 * t + 2], bb = 1 / T, pre = (gain ? gain[t] : mix[t]) * bb;
                double Ax = bb, Ay = 0, Az = bb, half = .5 * T, p0 = pre;
                if (aniso) { const double *z = aniso + 5 * t; double Lz = 3 * T - z[0] - z[2], det = z[0] * z[2] - z[1] * z[1];
                    if (z[0] > .01 * T && z[2] > .01 * T && Lz > .01 * T && det > 1e-4 * T * T) { Ax = z[2] / det; Ay = -z[1] / det; Az = z[0] / det; half = .5 * Lz; p0 = pre * T / sqrt(det); } }
                double e2 = Ax * ex[d] * ex[d] + 2 * Ay * ex[d] * ey[d] + Az * ey[d] * ey[d], e1 = (Ax * ux + Ay * uy) * ex[d] + (Ay * ux + Az * uy) * ey[d], e0 = Ax * ux * ux + 2 * Ay * ux * uy + Az * uy * uy;
                for (int i = 0; i < 3; i++) { double n0 = (gain ? 1 : src[18 * t + 6 * i]) * p0;
#pragma omp simd
                    for (long s = 0; s < S; s++) { double M = n0 * exp((ref - e2) * c[s] * c[s] + 2 * e1 * c[s] - e0); Mg[i][s] = (1 - mix[t]) * Mg[i][s] + M; Mh[i][s] = (1 - mix[t]) * Mh[i][s] + half * M; }
                    if (aniso) { const double *z = aniso + 5 * t; double m0 = (gain ? 1 : src[18 * t + 6 * i]) * pre * .8 * bb * bb, qe = ex[d] * z[3] + ey[d] * z[4], qu = ux * z[3] + uy * z[4], u2 = ux * ux + uy * uy, y = ex[d] * ux + ey[d] * uy;
#pragma omp simd
                        for (long s = 0; s < S; s++) { double C2 = (c[s] * c[s] - 2 * c[s] * y + u2) * bb, M = m0 * (c[s] * qe - qu) * exp(ref * c[s] * c[s] - C2); Mg[i][s] += M * (C2 - 2); Mh[i][s] += .5 * T * M * (C2 - 1); } } }
            }
            double *G = g + 3 * t * S, *Hh = h + 3 * t * S, An[3] = {0}, P[3] = {0}, En[3] = {0};
#pragma omp simd
            for (long s = 0; s < S; s++) {
                double z = sig[t] / c[s] * A / 12;
                double a00 = L[0][0] + 2 * z, a01 = L[0][1] + z, a02 = L[0][2] + z, a10 = L[1][0] + z, a11 = L[1][1] + 2 * z, a12 = L[1][2] + z, a20 = L[2][0] + z, a21 = L[2][1] + z, a22 = L[2][2] + 2 * z;
                double c00 = a11 * a22 - a12 * a21, c01 = a12 * a20 - a10 * a22, c02 = a10 * a21 - a11 * a20, D = 1 / (a00 * c00 + a01 * c01 + a02 * c02);
                double c10 = a02 * a21 - a01 * a22, c11 = a00 * a22 - a02 * a20, c12 = a01 * a20 - a00 * a21, c20 = a01 * a12 - a02 * a11, c21 = a02 * a10 - a00 * a12, c22 = a00 * a11 - a01 * a10;
                double sg = Mg[0][s] + Mg[1][s] + Mg[2][s], sh = Mh[0][s] + Mh[1][s] + Mh[2][s];
                double x0 = rg[0][s] + z * (sg + Mg[0][s]), x1 = rg[1][s] + z * (sg + Mg[1][s]), x2 = rg[2][s] + z * (sg + Mg[2][s]);
                G[s] = D * (c00 * x0 + c10 * x1 + c20 * x2); G[S + s] = D * (c01 * x0 + c11 * x1 + c21 * x2); G[2 * S + s] = D * (c02 * x0 + c12 * x1 + c22 * x2);
                x0 = rh[0][s] + z * (sh + Mh[0][s]); x1 = rh[1][s] + z * (sh + Mh[1][s]); x2 = rh[2][s] + z * (sh + Mh[2][s]);
                Hh[s] = D * (c00 * x0 + c10 * x1 + c20 * x2); Hh[S + s] = D * (c01 * x0 + c11 * x1 + c21 * x2); Hh[2 * S + s] = D * (c02 * x0 + c12 * x1 + c22 * x2);
            }
            for (int i = 0; i < 3; i++) {
                double *gi = G + i * S, *hi = Hh + i * S, R = 0, P2 = 0;
                for (long s = 0; s < S; s++) { An[i] += q[s] * gi[s]; P[i] += q[s] * c[s] * gi[s]; double e2 = c[s] * c[s] * gi[s] + hi[s]; En[i] += q[s] * e2; R += q[s] * c[s] * e2; P2 += q[s] * c[s] * c[s] * gi[s]; }
                double *mi = m + 27 * t + 9 * i; mi[4] += w * ex[d] * R; mi[5] += w * ey[d] * R; mi[6] += w * ex[d] * ex[d] * P2; mi[7] += w * ex[d] * ey[d] * P2; mi[8] += w * ey[d] * ey[d] * P2; mi[0] += w * An[i]; mi[1] += w * ex[d] * P[i]; mi[2] += w * ey[d] * P[i]; mi[3] += w * (En[i] / 1.5 - An[i]);
            }
            for (int k = 0; k < 3; k++) if ((nb[3 * t + k] < 0 || (plate && plate[3 * t + k] >= 0)) && f[k] > 0) {
                int wall = nb[3 * t + k] < 0, B0 = wall ? -1 - nb[3 * t + k] : plate[3 * t + k], u = (k + 1) % 3; double E = 0;
                for (long s = 0; s < S; s++) E += q[s] * c[s] * (c[s] * c[s] * (G[k * S + s] + G[u * S + s]) + Hh[k * S + s] + Hh[u * S + s]);
                if (gout) for (long s = 0; s < S; s++) { double *y = gout + 2 * ((B0 * ND + d) * S + s); y[0] = .5 * (G[k * S + s] + G[u * S + s]); y[1] = .5 * (Hh[k * S + s] + Hh[u * S + s]); }
                if (!wall) { double stop = 1 - through[2 * B0 + 1]; if (gout) for (long s = 0; s < 2 * S; s++) gout[2 * (B0 * ND + d) * S + s] *= stop; ar[B0] += stop * w * f[k] / 2 * (P[k] + P[u]); aE[B0] += stop * w * f[k] / 2 * E; continue; }
                ar[B0] += w * f[k] / 2 * (P[k] + P[u]); aE[B0] += w * f[k] / 2 * E;
            }
        }
#pragma omp critical
        { for (long i = 0; i < 3 * K; i++) for (int j = 0; j < 9; j++) tot[9 * i + j] += m[9 * i + j]; for (long i = 0; i < B; i++) { arr[i] += ar[i]; arrE[i] += aE[i]; } }
        free(g); free(h); free(m); free(ar); free(aE);
    }
    for (long i = 0; i < 3 * K; i++) {
        const double *a = tot + 9 * i; double *o = mom + 6 * i;
        for (int j = 0; j < 4; j++) o[j] = a[j];
        if (pr > 1e6) { o[4] = a[4]; o[5] = a[5]; continue; }       /* groups.py takes averages per triangle first: int c c^2 f, not relative to the flow */
        if (!full) continue;
        double ux = a[1] / a[0], uy = a[2] / a[0], E = 1.5 * (a[3] + a[0]), u2 = ux * ux + uy * uy;
        o[4] = a[4] - 2 * (a[6] * ux + a[7] * uy) - ux * E + 2 * a[0] * u2 * ux;
        o[5] = a[5] - 2 * (a[7] * ux + a[8] * uy) - uy * E + 2 * a[0] * u2 * uy;
    }
    if (stressout) for (long i = 0; i < 3 * K; i++) for (int j = 0; j < 3; j++) stressout[3 * i + j] = tot[9 * i + 6 + j];
    free(tot);
}
