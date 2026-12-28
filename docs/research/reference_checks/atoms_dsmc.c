/* DSMC of two gases, 0 = D and 1 = D2 (one weight for both), on the triangles of the solver. Pairs of one cell, scattering even in all directions, rate K(g) from a table per kind of pair
   (kind = sum of the numbers: D-D, D-D2, D2-D2). Walls as in collisions/atoms.py: a D is reflected (fixed or TRIM table, cosine law) or sticks; two that stick make one D2 (chance 1/2 each).
   Extension of audit_dsmc.c; driver atoms_dsmc.py. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static uint64_t s0, s1;
static inline double U(void) { uint64_t a = s0, b = s1; s0 = b; a ^= a << 23; s1 = a ^ b ^ (a >> 17) ^ (b >> 26); return ((s1 + b) >> 11) * 0x1.0p-53 + 0x1.0p-54; }
static inline double G(void) { return sqrt(-log(U())) * cos(6.283185307179586 * U()); }
typedef struct { double x, y, vx, vy, vz; int c; char s, dead; } P;
static long find(const double *a, long n, double x) { long i = 0; while (i < n - 2 && x > a[i + 1]) i++; return i; }

long run(long seed, long steps, long skip, double dt, double Wt, long K, const double *xy, const int *tri, const int *nb, const double *area,
         long B, const double *p0, const double *p1, const double *nor, const int *pcell, const double *zeta /* (2,B) */, const double *vwall /* D2, per panel */,
         long Q, const int *qpanel, const double *qrate, const double *qvb, const double *qdrift, const int *qs,
         const double *mass, long tabn, double lg0, double dlg, const double *tab /* (3,tabn) */,
         long kind /* 0 stick, 1 fixed, 2 table */, double chance, double keep, double lowest, double eV /* J */, long nE, const double *tE, long nA, const double *tA, const double *tR, const double *tQ,
         long batches, double *absorbed /* (batches,2,B) */, double *stuck /* (B) */, double *arrive /* (B) */, double *mom /* (2,K,5) */, double *info, long cap, const int *plate /* (K,3) panel on this side of a plate or -1; NULL: no plates */, const double *through /* (B,2), second: share that goes straight on */,
         long A, const int *apanel, const double *axy, const double *avel, const int *as, const double *acum, double arate /* A particles that come in one by one, drawn with chance acum (cumulative), arate per second */, double *up /* (2,B): sum of v^2 of what is caught */)
{
    s0 = 88172645463325252ULL + 7919 * seed; s1 = 362436069ULL * (seed + 3); for (int i = 0; i < 50; i++) U();
    P *a = malloc(cap * sizeof(P)); long N = 0; int *start = malloc((2 * K + 1) * sizeof(int)), *at = malloc(2 * K * sizeof(int)), *idx = malloc(cap * sizeof(int));
    double *carry = malloc(Q * sizeof(double)), *cc = malloc(3 * K * sizeof(double)), Km[3] = {0}; for (long q = 0; q < Q; q++) carry[q] = U(); for (long i = 0; i < 3 * K; i++) cc[i] = U();
    for (int k = 0; k < 3; k++) for (long i = 0; i < tabn; i++) if (tab[k * tabn + i] > Km[k]) Km[k] = tab[k * tabn + i];
    double Nsum[2] = {0}, met[3] = {0}, acarry = .5;
    for (long st = 0; st < steps; st++) {
        long bt = st < skip ? -1 : (st - skip) * batches / (steps - skip), old = N;
        for (long q = 0; q < Q; q++) {
            carry[q] += qrate[q] * dt / Wt; long k = (long)carry[q]; carry[q] -= k; int b = qpanel[q]; double nx = nor[2 * b], ny = nor[2 * b + 1], vb = qvb[q];
            double un = qdrift[3 * q] * nx + qdrift[3 * q + 1] * ny, ut = -qdrift[3 * q] * ny + qdrift[3 * q + 1] * nx, vs = .5 * (un + sqrt(un * un + 2 * vb * vb)), fm = vs * exp(-(vs - un) * (vs - un) / vb / vb), lo = un - 4.5 * vb > 0 ? un - 4.5 * vb : 0, hi = (un > 0 ? un : 0) + 4.5 * vb;
            for (; k > 0; k--) { if (N >= cap) return -1;
                double r = U(), v; do v = lo + (hi - lo) * U(); while (U() * fm > v * exp(-(v - un) * (v - un) / vb / vb)); double t = ut + vb * G();
                P *z = a + N++; z->x = p0[2 * b] + r * (p1[2 * b] - p0[2 * b]); z->y = p0[2 * b + 1] + r * (p1[2 * b + 1] - p0[2 * b + 1]); z->vx = v * nx - t * ny; z->vy = v * ny + t * nx; z->vz = qdrift[3 * q + 2] + vb * G(); z->c = pcell[b]; z->s = qs[q]; z->dead = 0; }
        }
        if (A > 0) { acarry += arate * dt / Wt; long k = (long)acarry; acarry -= k;
            for (; k > 0; k--) { if (N >= cap) return -1; double r = U(); long lo = 0, hi = A - 1; while (lo < hi) { long m = (lo + hi) / 2; if (acum[m] < r) lo = m + 1; else hi = m; }
                P *z = a + N++; z->x = axy[2 * lo]; z->y = axy[2 * lo + 1]; z->vx = avel[3 * lo]; z->vy = avel[3 * lo + 1]; z->vz = avel[3 * lo + 2]; z->c = pcell[apanel[lo]]; z->s = as[lo]; z->dead = 0; } }
        for (long i = 0; i < N; i++) { P *z = a + i; double left = i < old ? dt : dt * U();
            for (int hop = 0; hop < 100000; hop++) { const int *v = tri + 3 * z->c; double best = 1e300; int e = -1;
                for (int k = 0; k < 3; k++) { const double *q = xy + 2 * v[k], *r = xy + 2 * v[(k + 1) % 3]; double Nx = r[1] - q[1], Ny = q[0] - r[0], w = z->vx * Nx + z->vy * Ny; if (w <= 0) continue; double t = ((q[0] - z->x) * Nx + (q[1] - z->y) * Ny) / w; if (t < best) { best = t; e = k; } }
                if (best < 0) best = 0;
                if (e < 0 || best >= left) { z->x += z->vx * left; z->y += z->vy * left; break; }
                z->x += z->vx * best; z->y += z->vy * best; left -= best; int m = nb[3 * z->c + e], own = plate ? plate[3 * z->c + e] : -1; if (m >= 0 && (own < 0 || U() < through[2 * own + 1])) { z->c = m; continue; }
                int b = own >= 0 ? own : -1 - m; double Z = zeta[z->s * B + b], u = U(); if (!z->s && bt >= 0) arrive[b] += 1;
                if (u < Z) { if (bt >= 0) { absorbed[(bt * 2 + z->s) * B + b] += 1; up[z->s * B + b] += z->vx * z->vx + z->vy * z->vy + z->vz * z->vz; } z->dead = 1; break; }
                double nx = nor[2 * b], ny = nor[2 * b + 1];
                if (!z->s) {
                    double v2 = z->vx * z->vx + z->vy * z->vy + z->vz * z->vz, E = .5 * mass[0] * v2 / eV, p = 0, f = 0;
                    if (kind && E > lowest) {
                        if (kind == 1) { p = chance; f = keep; }
                        else { double cs = -(z->vx * nx + z->vy * ny) / sqrt(v2), An = acos(cs > 1 ? 1 : cs < 0 ? 0 : cs) * 57.29577951308232, Ee = E < tE[nE - 1] ? E : tE[nE - 1]; long i0 = find(tE, nE, Ee), j0 = find(tA, nA, An);
                            double fe = (Ee - tE[i0]) / (tE[i0 + 1] - tE[i0]), fa = (An - tA[j0]) / (tA[j0 + 1] - tA[j0]), w[4]; if (fa > 1) fa = 1; w[0] = (1 - fe) * (1 - fa); w[1] = (1 - fe) * fa; w[2] = fe * (1 - fa); w[3] = fe * fa;
                            long at_[4] = {i0 * nA + j0, i0 * nA + j0 + 1, (i0 + 1) * nA + j0, (i0 + 1) * nA + j0 + 1}; double r = U(); long k = (long)((r - .1) / .2 + 1) - 1; if (k < 0) k = 0; if (k > 3) k = 3; double fr = (r - .1) / .2 - k;
                            for (int y = 0; y < 4; y++) { p += w[y] * tR[at_[y]]; f += w[y] * ((1 - fr) * tQ[5 * at_[y] + k] + fr * tQ[5 * at_[y] + k + 1]); }
                            if (f < 1e-3) f = 1e-3; if (f > 1) f = 1; }
                        if (p > 1 - Z) p = 1 - Z;
                    }
                    if (u < Z + p) { double V = sqrt(f * v2), c2 = U(), cn = sqrt(c2), sn = sqrt(1 - c2), h = 6.283185307179586 * U(), t = V * sn * cos(h); z->vx = V * cn * nx - t * ny; z->vy = V * cn * ny + t * nx; z->vz = V * sn * sin(h); continue; }
                    if (bt >= 0) stuck[b] += 1;
                    if (U() < .5) { z->dead = 1; break; }
                    z->s = 1;
                }
                double vb = vwall[b], vn = vb * sqrt(-log(U())), t = vb * G(); z->vx = vn * nx - t * ny; z->vy = vn * ny + t * nx; z->vz = vb * G(); } }
        for (long i = 0; i < N;) if (a[i].dead) a[i] = a[--N]; else i++;
        memset(start, 0, (2 * K + 1) * sizeof(int)); for (long i = 0; i < N; i++) start[2 * a[i].c + a[i].s + 1]++; for (long c = 0; c < 2 * K; c++) start[c + 1] += start[c];
        memcpy(at, start, 2 * K * sizeof(int)); for (long i = 0; i < N; i++) idx[at[2 * a[i].c + a[i].s]++] = (int)i;
        for (long c = 0; c < K; c++) {
            /* half before and half after the collisions of the step: only before, what a collision made fast is counted half a step too little (T of D2 4 to 6 % too low with D of 5 eV; found 2026-12-28) */
#define SAMPLE if (bt >= 0) for (int s = 0; s < 2; s++) for (long i = start[2 * c + s]; i < start[2 * c + s + 1]; i++) { const P *z = a + idx[i]; double *m = mom + 5 * (s * K + c); m[0] += .5; m[1] += .5 * z->vx; m[2] += .5 * z->vy; m[3] += .5 * (z->vx * z->vx + z->vy * z->vy + z->vz * z->vz); Nsum[s] += .5; }
            SAMPLE
            for (int A_ = 0; A_ < 2; A_++) for (int B_ = A_; B_ < 2; B_++) { int kd = A_ + B_; if (Km[kd] == 0) continue;
                const int *I = idx + start[2 * c + A_], *J = idx + start[2 * c + B_]; long n1 = start[2 * c + A_ + 1] - start[2 * c + A_], n2 = start[2 * c + B_ + 1] - start[2 * c + B_]; if (n1 < 1 || n2 < 1 || (A_ == B_ && n1 < 2)) continue;
                double *y = cc + 3 * c + kd; *y += (A_ == B_ ? .5 * n1 * (n1 - 1) : (double)n1 * n2) * Wt * Km[kd] * dt / area[c]; long k = (long)*y; *y -= k; const double *T = tab + kd * tabn; double M = mass[A_] + mass[B_], fa = mass[B_] / M, fb = mass[A_] / M;
                for (; k > 0; k--) { long i = (long)(U() * n1), j; if (A_ == B_) { j = (long)(U() * (n1 - 1)); if (j >= i) j++; } else j = (long)(U() * n2);
                    P *p = a + I[i], *q = a + J[j]; double dx = p->vx - q->vx, dy = p->vy - q->vy, dz = p->vz - q->vz, g = sqrt(dx * dx + dy * dy + dz * dz), u = (log(g + 1e-300) - lg0) / dlg; long m = u < 0 ? 0 : u >= tabn - 1 ? tabn - 2 : (long)u; double f = u < 0 ? 0 : u > tabn - 1 ? 1 : u - m;
                    if (U() * Km[kd] > T[m] + f * (T[m + 1] - T[m])) continue; if (bt >= 0) met[kd]++;
                    double ct = 2 * U() - 1, sn = sqrt(1 - ct * ct), h = 6.283185307179586 * U(), hx = g * ct, hy = g * sn * cos(h), hz = g * sn * sin(h), mx = fb * p->vx + fa * q->vx, my = fb * p->vy + fa * q->vy, mz = fb * p->vz + fa * q->vz;
                    p->vx = mx + fa * hx; p->vy = my + fa * hy; p->vz = mz + fa * hz; q->vx = mx - fb * hx; q->vy = my - fb * hy; q->vz = mz - fb * hz; } }
            SAMPLE
        }
    }
    info[0] = Nsum[0] / (steps - skip); info[1] = Nsum[1] / (steps - skip); for (int k = 0; k < 3; k++) info[2 + k] = met[k]; free(a); free(start); free(at); free(idx); free(carry); free(cc); return N;
}
