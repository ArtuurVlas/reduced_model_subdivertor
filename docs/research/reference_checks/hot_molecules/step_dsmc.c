/* Particle simulation in which the approximations of collisions/groups.py can be switched on one by one (step_dsmc.py). Changed copy of audit_dsmc.c.
   Every molecule carries the number of its temperature group: 0 after a wall, after a collision by the rule of groups.exchange. In reality (all modes 0) the number does nothing.
   rates = 1: collision rate per pair of groups instead of K(g).  inside = 1: collisions in a group as in the solver (ES-BGK in group 0, BGK with a third of the heat flux in the others);
   inside = 2: all collisions of the group, products from the moments of the group.  products = 1: products of two groups from the moments of the groups instead of the two molecules;
   products = 2: and all products that reach a group (with the relaxation inside a hot group) melted into one Gaussian. 112 is the model of collisions/groups.py itself.
   Standard DSMC (Bird): molecules on the solver's triangles, binary collisions between molecules of one cell, isotropic scattering.
   Collision rate of a pair K(g) = K0 (g/g0)^p: p = 0 Maxwell molecules (viscosity ~ T), p = 2 - 2 omega for the VHS model. See audit_dsmc.py.
   tabn > 0: K(g) from tab instead, linear in log g (hot_molecules/hot_dsmc.py). */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static uint64_t s0, s1;
static inline double U(void) { uint64_t a = s0, b = s1; s0 = b; a ^= a << 23; s1 = a ^ b ^ (a >> 17) ^ (b >> 26); return ((s1 + b) >> 11) * 0x1.0p-53 + 0x1.0p-54; }
static inline double G(void) { return sqrt(-log(U())) * cos(6.283185307179586 * U()); }   /* standard deviation 1/sqrt(2): times sqrt(2kT/m) */
typedef struct { double x, y, vx, vy, vz; int c, dead, k, hit; } P;
static double clipq = 0, drawn = 0;
static inline double sq(const P *z) { return z->vx * z->vx + z->vy * z->vy + z->vz * z->vz; }
/* Drawn velocities keep momentum and energy of a cell only on average, while the model keeps them exactly. Left alone, the surplus of a cell wanders and the run is ten times noisier.
   So every cell remembers its surplus (o: momentum x, y, energy; o[3], o[4]: its molecules and their energy) and the next draws give it back. */
static void settle(P *z, double ux, double uy, double *o, double wx, double wy, double was)
{
    double e = o[2] / o[4], g; e = e > .1 ? .1 : e < -.1 ? -.1 : e; g = sqrt(1 - e);
    z->vx = ux + g * (z->vx - ux) - o[0] / o[3]; z->vy = uy + g * (z->vy - uy) - o[1] / o[3]; z->vz *= g; o[0] += z->vx - wx; o[1] += z->vy - wy; o[2] += sq(z) - was;
}
/* velocity from a Gaussian with mean u, covariance S (xx, xy, yy, zz) and mean of C C^2 h (Shakhov's form; the factor is cut to 0 ... 4) */
static void draw(P *z, double ux, double uy, const double *S, double hx, double hy)
{
    double th = (S[0] + S[2] + S[3]) / 3, a, b, c, d; int ok = S[0] > .01 * th && S[2] > .01 * th && S[3] > .01 * th && S[0] * S[2] - S[1] * S[1] > 1e-4 * th * th;
    a = ok ? sqrt(S[0]) : sqrt(th); b = ok ? S[1] / a : 0; c = ok ? sqrt(S[2] - b * b) : a; d = ok ? sqrt(S[3]) : a;
    for (;;) { double r = 1.4142135623730951 * G(), s = 1.4142135623730951 * G(), q = 1.4142135623730951 * G(), x = a * r, y = b * r + c * s, w = d * q, C2 = x * x + y * y + w * w;
        double f = 1 + (hx * x + hy * y) / (5 * th * th) * (C2 / (2 * th) - 2.5); drawn++; if (f < 0 || f > 4) clipq++;
        if (4 * U() < f) { z->vx = ux + x; z->vy = uy + y; z->vz = w; return; } }
}
/* moments counted in r (number, v, v v, v v^2) to n, u, covariance, heat, T: the layout of D */
static void moments(const double *r, double *d)
{
    double n = r[0], u = r[1] / n, v = r[2] / n, xx = r[3] / n - u * u, xy = r[4] / n - u * v, yy = r[5] / n - v * v, zz = r[6] / n, u2 = u * u + v * v, th = (xx + yy + zz) / 3;
    d[1] = u; d[2] = v; d[3] = xx; d[4] = xy; d[5] = yy; d[6] = zz; d[9] = th; d[7] = r[7] / n - u * (u2 + 3 * th) - 2 * (xx * u + xy * v); d[8] = r[8] / n - v * (u2 + 3 * th) - 2 * (xy * u + yy * v);
}
static inline void count(const P *z, double *r) { double v2 = sq(z); r[0] += 1; r[1] += z->vx; r[2] += z->vy; r[3] += z->vx * z->vx; r[4] += z->vx * z->vy; r[5] += z->vy * z->vy; r[6] += z->vz * z->vz; r[7] += z->vx * v2; r[8] += z->vy * v2; }
/* products = 2: count what is made for this cell and group, then draw from one Gaussian with the moments of all of it */
static void melt(P *z, double *r, const double *d) { count(z, r); if (d[0] >= 30) draw(z, d[1], d[2], d + 3, d[7], d[8]); }
long run(long seed, long steps, long skip, double dt, double Wt, long K, const double *xy, const int *tri, const int *nb, const double *area,
         long B, const double *p0, const double *p1, const double *nor, const int *pcell, const double *zeta, const double *vwall,
         long Q, const int *qpanel, const double *qrate, const double *qvb, const double *qdrift, double K0, double g0, double p, double gmax,
         long batches, double *absorbed, double *energy, double *mom, double *info, long cap, long tabn, double lg0, double dlg, const double *tab,
         long NG, const double *lim, const double *wid, const double *start_T, const int *qgroup, long rates, long inside, long products, double window,
         long ns, double ls0, double dls, const double *self, long np, long nq, double lp0, double dlp, const double *pair, double *gn)
{
    s0 = 88172645463325252ULL + 7919 * seed; s1 = 362436069ULL * (seed + 3); for (int i = 0; i < 50; i++) U();
    P *a = malloc(cap * sizeof(P)); long N = 0; int *start = malloc((K + 1) * sizeof(int)), *at = malloc(K * sizeof(int)), *idx = malloc(cap * sizeof(int)); double *carry = malloc(Q * sizeof(double)), *cc = calloc(K, sizeof(double)); for (long q = 0; q < Q; q++) carry[q] = U();
    double *R = calloc(K * NG * 9, sizeof(double)), *D = calloc(K * NG * 11, sizeof(double)), *KK = calloc(K * NG * NG, sizeof(double)), *KM = calloc(K, sizeof(double)), wsum = 0;
    /* D per cell and group: n, u (2), covariance (4), heat (2), T in (m/s)^2 = k T / m, own rate */
    for (long c = 0; c < K; c++) for (long g = 0; g < NG; g++) { double *d = D + 11 * (c * NG + g); d[9] = start_T[g]; d[3] = d[5] = d[6] = d[9]; }
    double *M = calloc(K * NG * 9, sizeof(double)), *MD = calloc(K * NG * 11, sizeof(double)), *O = calloc(5 * K, sizeof(double)), pairs = 0, clipped = 0, Nsum = 0, Ein = 0, Erel = 0, Epro = 0, Eall = 0, Ereal = 0;   /* energy that comes in; that the relaxation and the drawn products add (should be 0) */
    for (long st = 0; st < steps; st++) {
        long bt = st < skip ? -1 : 0, bh = st * batches / steps, old = N;                  /* bh: part of the whole run, start-up included */
        for (long q = 0; q < Q; q++) {
            carry[q] += qrate[q] * dt / Wt; long k = (long)carry[q]; carry[q] -= k; int b = qpanel[q]; double nx = nor[2 * b], ny = nor[2 * b + 1], vb = qvb[q];
            double un = qdrift[3 * q] * nx + qdrift[3 * q + 1] * ny, ut = -qdrift[3 * q] * ny + qdrift[3 * q + 1] * nx, vs = .5 * (un + sqrt(un * un + 2 * vb * vb)), fm = vs * exp(-(vs - un) * (vs - un) / vb / vb), lo = un - 4.5 * vb > 0 ? un - 4.5 * vb : 0, hi = (un > 0 ? un : 0) + 4.5 * vb;
            for (; k > 0; k--) { if (N >= cap) return -1;
                double r = U(), v; do v = lo + (hi - lo) * U(); while (U() * fm > v * exp(-(v - un) * (v - un) / vb / vb)); double t = ut + vb * G();
                P *z = a + N++; z->x = p0[2 * b] + r * (p1[2 * b] - p0[2 * b]); z->y = p0[2 * b + 1] + r * (p1[2 * b + 1] - p0[2 * b + 1]); z->vx = v * nx - t * ny; z->vy = v * ny + t * nx; z->vz = qdrift[3 * q + 2] + vb * G(); z->c = pcell[b]; z->dead = 0; z->k = qgroup[q]; if (bt >= 0) Ein += sq(z); }
        }
        for (long i = 0; i < N; i++) { P *z = a + i; double left = i < old ? dt : dt * U();
            for (int hop = 0; hop < 100000; hop++) { const int *v = tri + 3 * z->c; double best = 1e300; int e = -1;
                for (int k = 0; k < 3; k++) { const double *q = xy + 2 * v[k], *r = xy + 2 * v[(k + 1) % 3]; double Nx = r[1] - q[1], Ny = q[0] - r[0], w = z->vx * Nx + z->vy * Ny; if (w <= 0) continue; double t = ((q[0] - z->x) * Nx + (q[1] - z->y) * Ny) / w; if (t < best) { best = t; e = k; } }
                if (best < 0) best = 0;
                if (e < 0 || best >= left) { z->x += z->vx * left; z->y += z->vy * left; break; }
                z->x += z->vx * best; z->y += z->vy * best; left -= best; int m = nb[3 * z->c + e]; if (m >= 0) { z->c = m; continue; }
                int b = -1 - m; if (U() < zeta[b]) { absorbed[bh * B + b] += 1; if (bt >= 0) { energy[b] += z->vx * z->vx + z->vy * z->vy + z->vz * z->vz; } z->dead = 1; break; }
                double vb = vwall[b], vn = vb * sqrt(-log(U())), t = vb * G(); z->vx = vn * nor[2 * b] - t * nor[2 * b + 1]; z->vy = vn * nor[2 * b + 1] + t * nor[2 * b]; z->vz = vb * G(); z->k = 0; } }
        for (long i = 0; i < N;) if (a[i].dead) a[i] = a[--N]; else i++;
        memset(start, 0, (K + 1) * sizeof(int)); for (long i = 0; i < N; i++) start[a[i].c + 1]++; for (long c = 0; c < K; c++) start[c + 1] += start[c];
        memcpy(at, start, K * sizeof(int)); for (long i = 0; i < N; i++) idx[at[a[i].c]++] = (int)i;
        if (NG > 1 || rates) {
            double keep = 1 - 1 / fmin(window, .3 * st + 1); wsum = keep * wsum + 1; for (long i = 0; i < K * NG * 9; i++) { R[i] *= keep; M[i] *= keep; }
            for (long i = 0; i < N; i++) { const P *z = a + i; count(z, R + 9 * (z->c * NG + z->k)); }
            if (st % 20 == 0) for (long c = 0; c < K; c++) {
                for (long g = 0; g < NG; g++) { const double *r = R + 9 * (c * NG + g); double *d = D + 11 * (c * NG + g), n = r[0]; d[0] = n / wsum * Wt / area[c]; if (n < 30) continue;
                    moments(r, d); }
                if (products == 2) for (long g = 0; g < NG; g++) { const double *r = M + 9 * (c * NG + g); double *d = MD + 11 * (c * NG + g); d[0] = r[0]; if (r[0] >= 30) moments(r, d); }
                if (!rates) continue; KM[c] = 0;
                for (long g = 0; g < NG; g++) { double *d = D + 11 * (c * NG + g), x = (log(d[9]) - ls0) / dls; x = x < 0 ? 0 : x > ns - 1.001 ? ns - 1.001 : x; long i = (long)x; d[10] = self[i] + (x - i) * (self[i + 1] - self[i]);
                    for (long h = 0; h <= g; h++) { double *e = D + 11 * (c * NG + h), k = 2 * d[10]; if (h < g) { double sl = (d[1] - e[1]) * (d[1] - e[1]) + (d[2] - e[2]) * (d[2] - e[2]), sq = 3 * (d[9] + e[9]) + sl, p = (.5 * log(sq) - lp0) / dlp, q = sl / sq * (nq - 1.001);
                            p = p < 0 ? 0 : p > np - 1.001 ? np - 1.001 : p; long i1 = (long)p, j1 = (long)q; p -= i1; q -= j1; k = exp((1 - p) * ((1 - q) * pair[i1 * nq + j1] + q * pair[i1 * nq + j1 + 1]) + p * ((1 - q) * pair[(i1 + 1) * nq + j1] + q * pair[(i1 + 1) * nq + j1 + 1])); }
                        KK[(c * NG + g) * NG + h] = KK[(c * NG + h) * NG + g] = k; if (k > KM[c]) KM[c] = k; } } }
        }
        for (long c = 0; c < K; c++) { double *o = O + 5 * c; o[3] = start[c + 1] - start[c]; o[4] = 0; for (int i = start[c]; i < start[c + 1]; i++) o[4] += sq(a + idx[i]); }
        /* Before the pair collisions: only then are the moments D those of the molecules that relax. After them, the products just made would be replaced by gas with the moments
           from before, and energy would vanish: a small error per step (order dt), but it adds up over the hundreds of steps that a molecule stays. */
        if (inside == 1) for (long i = 0; i < N; i++) { P *z = a + i; const double *d = D + 11 * (z->c * NG + z->k); double S[4];
            if (U() > -expm1(-d[10] * d[0] * dt * (z->k ? 1 : 2. / 3))) continue; double was = sq(z), wx = z->vx, wy = z->vy;
            if (z->k) { S[0] = S[2] = S[3] = d[9]; S[1] = 0; draw(z, d[1], d[2], S, d[7] / 3, d[8] / 3); if (products == 2) melt(z, M + 9 * (z->c * NG + z->k), MD + 11 * (z->c * NG + z->k)); }
            else { for (int m = 0; m < 4; m++) S[m] = (m == 1 ? 0 : 1.5 * d[9]) - .5 * d[3 + m]; draw(z, d[1], d[2], S, 0, 0); } settle(z, d[1], d[2], O + 5 * z->c, wx, wy, was); if (bt >= 0) Erel += sq(z) - was; }
        for (long i = 0; i < N; i++) a[i].hit = 0;
        double Km = K0 * pow(gmax / g0, p); if (tabn) { Km = 0; for (long i = 0; i < tabn; i++) if (tab[i] > Km) Km = tab[i]; }
        for (long c = 0; c < K; c++) { long n = start[c + 1] - start[c]; const int *id = idx + start[c];
            if (bt >= 0) for (long i = 0; i < n; i++) { const P *z = a + id[i]; double *m = mom + 5 * c; m[0] += 1; m[1] += z->vx; m[2] += z->vy; m[3] += z->vx * z->vx + z->vy * z->vy + z->vz * z->vz; }
            if (bt >= 0) for (long i = 0; i < n; i++) gn[c * NG + a[id[i]].k] += 1;
            if (n < 2 || K0 == 0) continue; if (rates) Km = KM[c]; cc[c] += .5 * n * (n - 1) * Wt * Km * dt / area[c]; long k = (long)cc[c]; cc[c] -= k;
            for (; k > 0; k--) { long i = (long)(U() * n), j = (long)(U() * (n - 1)); if (j >= i) j++; P *A = a + id[i], *C = a + id[j]; double dx = A->vx - C->vx, dy = A->vy - C->vy, dz = A->vz - C->vz, g = sqrt(dx * dx + dy * dy + dz * dz);
                double *di = D + 11 * (c * NG + A->k), *dj = D + 11 * (c * NG + C->k); int fresh = !A->hit && !C->hit && R[9 * (c * NG + A->k)] >= 30 && R[9 * (c * NG + C->k)] >= 30;   /* otherwise the real collision: after a second collision in one step, or with fewer than 30 molecules counted, D is not the mean of these molecules */
                if (rates) { if (inside == 1 && A->k == C->k) continue; if (U() * Km > KK[(c * NG + A->k) * NG + C->k]) continue;
                    if (inside == 2 && A->k == C->k && fresh) { A->hit = C->hit = 1; double S[4]; for (int m = 0; m < 4; m++) S[m] = .5 * di[3 + m] + (m == 1 ? 0 : .5 * di[9]); draw(A, di[1], di[2], S, 2 * di[7] / 3, 2 * di[8] / 3); draw(C, di[1], di[2], S, 2 * di[7] / 3, 2 * di[8] / 3); pairs++; continue; } }
                else if (tabn) { double u = (log(g + 1e-300) - lg0) / dlg; long m = u < 0 ? 0 : u >= tabn - 1 ? tabn - 2 : (long)u; double f = u < 0 ? 0 : u > tabn - 1 ? 1 : u - m; if (U() * Km > tab[m] + f * (tab[m + 1] - tab[m])) continue; }
                else if (p != 0) { if (g > gmax) clipped++; if (U() > pow(g / gmax, p)) continue; } pairs++; A->hit = C->hit = 1;
                double ct = 2 * U() - 1, sn = sqrt(1 - ct * ct), f = 6.283185307179586 * U(), hx = .5 * g * ct, hy = .5 * g * sn * cos(f), hz = .5 * g * sn * sin(f), mx = .5 * (A->vx + C->vx), my = .5 * (A->vy + C->vy), mz = .5 * (A->vz + C->vz);
                if (A->k != C->k) { double sA = g > 0 ? .5 + (hx * dx + hy * dy + hz * dz) / (g * g) : .5, Ti = di[9], Tj = dj[9], T0 = D[11 * c * NG + 9], mid = .5 * (Ti + Tj), gap = Ti - Tj; long b = 0; while (b < NG - 1 && mid / T0 > lim[b]) b++;
                    double q = wid[b], wide = (sqrt(q) - 1 / sqrt(q)) * mid; wide = fabs(gap) > wide ? gap : gap > 0 ? wide : -wide;
                    for (int m = 0; m < 2; m++) { double s = m ? 1 - sA : sA, t = (mid + wide * (s - .5)) / T0; int k = 0; while (k < NG - 1 && t >= lim[k]) k++; if (m) C->k = k; else A->k = k; }
                    if (products && bt >= 0) { double e = sq(A) + sq(C); Eall += e; if (!fresh) Ereal += e; }
                    if (products && fresh) { double was = sq(A) + sq(C); double Dx = di[1] - dj[1], Dy = di[2] - dj[2], D2 = Dx * Dx + Dy * Dy;
                        for (int m = 0; m < 2; m++) { double s = m ? 1 - sA : sA, r = 1 - s, p1 = s * (3 * s - 1) / 2, p2 = r * (2 - 3 * s) / 2, th = s * Ti + r * Tj, dv1[4], dv2[4], S[4];
                            for (int l = 0; l < 4; l++) { double e = l == 1 ? 0 : 1; dv1[l] = di[3 + l] - e * Ti; dv2[l] = dj[3 + l] - e * Tj; S[l] = e * th + p1 * dv1[l] + p2 * dv2[l]; }
                            S[0] += s * r / 2 * (D2 - Dx * Dx); S[1] -= s * r / 2 * Dx * Dy; S[2] += s * r / 2 * (D2 - Dy * Dy); S[3] += s * r / 2 * D2;
                            double e0 = s * dv1[0] - r * dv2[0], e1 = s * dv1[1] - r * dv2[1], e2 = s * dv1[2] - r * dv2[2];
                            P *z = m ? C : A; double old_ = sq(z), wx = z->vx, wy = z->vy, ux = s * di[1] + r * dj[1], uy = s * di[2] + r * dj[2]; draw(z, ux, uy, S, s * s * di[7] + r * r * dj[7] + 3 * s * r * (e0 * Dx + e1 * Dy), s * s * di[8] + r * r * dj[8] + 3 * s * r * (e1 * Dx + e2 * Dy)); if (products == 2) melt(z, M + 9 * (c * NG + z->k), MD + 11 * (c * NG + z->k)); settle(z, ux, uy, O + 5 * c, wx, wy, old_); }
                        if (bt >= 0) Epro += sq(A) + sq(C) - was; continue; } }
                A->vx = mx + hx; A->vy = my + hy; A->vz = mz + hz; C->vx = mx - hx; C->vy = my - hy; C->vz = mz - hz; } }
        if (bt >= 0) Nsum += N;
    }
    info[0] = Nsum / (steps - skip); info[1] = pairs; info[2] = drawn ? clipq / drawn : 0; info[3] = Erel / Ein; info[4] = Epro / Ein; info[5] = Eall > 0 ? Ereal / Eall : 0; free(a); free(start); free(at); free(idx); free(carry); free(cc); free(O); free(M); free(MD); return N;
}
