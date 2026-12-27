/* DSMC of a gas whose molecules rotate: audit_dsmc.c plus a rotational energy per molecule (two classical degrees of freedom) and Borgnakke-Larsen exchange.
   Energies in units m/2, so [(m/s)^2]: translation v^2, rotation e. A wall or source at vb = sqrt(2kT/m) gives e = -vb^2 log U.
   Collision rate of a pair K(g) from tab (linear in log g), scattering VSS with exponent alpha (1: isotropic; the caller scales tab so that the viscosity stays the same).
   A share phi of the collisions is inelastic: all energy of the pair (g^2/2 + e1 + e2 = E) is shared out anew, x = part in translation with density sqrt(x) K(g(x)) (1 - x): detailed balance.
   Two functions: run (triangles of the solver, as audit_dsmc.c), box (one dimension: plates, or a uniform gas when both walls are specular). See rotation_dsmc.py. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static uint64_t s0, s1;
static inline double U(void) { uint64_t a = s0, b = s1; s0 = b; a ^= a << 23; s1 = a ^ b ^ (a >> 17) ^ (b >> 26); return ((s1 + b) >> 11) * 0x1.0p-53 + 0x1.0p-54; }
static inline double G(void) { return sqrt(-log(U())) * cos(6.283185307179586 * U()); }
static void start_random(long seed) { s0 = 88172645463325252ULL + 7919 * seed; s1 = 362436069ULL * (seed + 3); for (int i = 0; i < 50; i++) U(); }
typedef struct { double x, y, vx, vy, vz, e; int c, dead; } P;
static long tabn; static double lg0, dlg, alpha, phi, Km; static const double *tab; static double *top; static double inelastic;
static inline double rate(double g, const double *t) { double u = (log(g + 1e-300) - lg0) / dlg; if (u <= 0) return t[0]; if (u >= tabn - 1) return t[tabn - 1]; long m = (long)u; return t[m] + (u - m) * (t[m + 1] - t[m]); }
static void set(long n, double l, double d, const double *t, double al, double ph) { tabn = n; lg0 = l; dlg = d; tab = t; alpha = al; phi = ph; Km = 0; inelastic = 0; free(top); top = malloc(n * sizeof(double)); for (long i = 0; i < n; i++) { if (t[i] > Km) Km = t[i]; top[i] = Km; } }
static int collide(P *A, P *C) {
    double dx = A->vx - C->vx, dy = A->vy - C->vy, dz = A->vz - C->vz, g = sqrt(dx * dx + dy * dy + dz * dz), h = g; if (U() * Km > rate(g, tab)) return 0;
    if (phi > 0 && U() < phi) { double E = .5 * g * g + A->e + C->e, gm = sqrt(2 * E), Kt = top[0], x; { double u = (log(gm + 1e-300) - lg0) / dlg; long m = u < 0 ? 0 : u >= tabn - 1 ? tabn - 1 : (long)u + 1; Kt = top[m]; }
        do { x = U(); h = gm * sqrt(x); } while (U() * .38490017945975 * Kt > sqrt(x) * (1 - x) * rate(h, tab));
        double r = (1 - x) * E, f = U(); A->e = f * r; C->e = r - A->e; inelastic++; }
    double ct = alpha == 1 ? 2 * U() - 1 : 2 * pow(U(), 1 / alpha) - 1, sn = sqrt(1 - ct * ct), f = 6.283185307179586 * U(), cf = cos(f), sf = sin(f), hx, hy, hz;
    if (alpha == 1 || g < 1e-9) { hx = h * ct; hy = h * sn * cf; hz = h * sn * sf; }
    else { double q = sqrt(dy * dy + dz * dz), s = h / g; if (q < 1e-9 * g) { hx = h * ct * (dx > 0 ? 1 : -1); hy = h * sn * cf; hz = h * sn * sf; } else { hx = s * (ct * dx + sn * sf * q); hy = s * (ct * dy + sn * (g * dz * cf - dx * dy * sf) / q); hz = s * (ct * dz - sn * (g * dy * cf + dx * dz * sf) / q); } }
    double mx = .5 * (A->vx + C->vx), my = .5 * (A->vy + C->vy), mz = .5 * (A->vz + C->vz); hx *= .5; hy *= .5; hz *= .5;
    A->vx = mx + hx; A->vy = my + hy; A->vz = mz + hz; C->vx = mx - hx; C->vy = my - hy; C->vz = mz - hz; return 1;
}
#define TALLY(o) if (bt >= 0) { double *T_ = flow + 6 * (bt * B + b); T_[o] += 1; T_[o + 1] += z->vx * z->vx + z->vy * z->vy + z->vz * z->vz; T_[o + 2] += z->e; }
/* flow (batches, B, 6): arriving at panel b: number, translational and rotational energy; the same for what leaves it again. mom (batches, K, 5): number, vx, vy, v^2, e. qe: 2kT/m of the rotation of source q. */
long run(long seed, long steps, long skip, double dt, double Wt, long K, const double *xy, const int *tri, const int *nb, const double *area,
         long B, const double *p0, const double *p1, const double *nor, const int *pcell, const double *zeta, const double *vwall,
         long Q, const int *qpanel, const double *qrate, const double *qvb, const double *qe, long n_, double l_, double d_, const double *t_, double al, double ph,
         long batches, double *flow, double *mom, double *info, long cap)
{
    start_random(seed); set(n_, l_, d_, t_, al, ph);
    P *a = malloc(cap * sizeof(P)); long N = 0; int *start = malloc((K + 1) * sizeof(int)), *at = malloc(K * sizeof(int)), *idx = malloc(cap * sizeof(int)); double *carry = malloc(Q * sizeof(double)), *cc = calloc(K, sizeof(double)); for (long q = 0; q < Q; q++) carry[q] = U();
    double pairs = 0, Nsum = 0;
    for (long st = 0; st < steps; st++) {
        long bt = st < skip ? -1 : (st - skip) * batches / (steps - skip); long old = N;
        for (long q = 0; q < Q; q++) {
            carry[q] += qrate[q] * dt / Wt; long k = (long)carry[q]; carry[q] -= k; int b = qpanel[q]; double nx = nor[2 * b], ny = nor[2 * b + 1], vb = qvb[q];
            for (; k > 0; k--) { if (N >= cap) return -1;
                double r = U(), v = vb * sqrt(-log(U())), t = vb * G();
                P *z = a + N++; z->x = p0[2 * b] + r * (p1[2 * b] - p0[2 * b]); z->y = p0[2 * b + 1] + r * (p1[2 * b + 1] - p0[2 * b + 1]); z->vx = v * nx - t * ny; z->vy = v * ny + t * nx; z->vz = vb * G(); z->e = -qe[q] * log(U()); z->c = pcell[b]; z->dead = 0; TALLY(3) }
        }
        for (long i = 0; i < N; i++) { P *z = a + i; double left = i < old ? dt : dt * U();
            for (int hop = 0; hop < 100000; hop++) { const int *v = tri + 3 * z->c; double best = 1e300; int e = -1;
                for (int k = 0; k < 3; k++) { const double *q = xy + 2 * v[k], *r = xy + 2 * v[(k + 1) % 3]; double Nx = r[1] - q[1], Ny = q[0] - r[0], w = z->vx * Nx + z->vy * Ny; if (w <= 0) continue; double t = ((q[0] - z->x) * Nx + (q[1] - z->y) * Ny) / w; if (t < best) { best = t; e = k; } }
                if (best < 0) best = 0;
                if (e < 0 || best >= left) { z->x += z->vx * left; z->y += z->vy * left; break; }
                z->x += z->vx * best; z->y += z->vy * best; left -= best; int m = nb[3 * z->c + e]; if (m >= 0) { z->c = m; continue; }
                int b = -1 - m; TALLY(0) if (U() < zeta[b]) { z->dead = 1; break; }
                double vb = vwall[b], vn = vb * sqrt(-log(U())), t = vb * G(); z->vx = vn * nor[2 * b] - t * nor[2 * b + 1]; z->vy = vn * nor[2 * b + 1] + t * nor[2 * b]; z->vz = vb * G(); z->e = -vb * vb * log(U()); TALLY(3) } }
        for (long i = 0; i < N;) if (a[i].dead) a[i] = a[--N]; else i++;
        memset(start, 0, (K + 1) * sizeof(int)); for (long i = 0; i < N; i++) start[a[i].c + 1]++; for (long c = 0; c < K; c++) start[c + 1] += start[c];
        memcpy(at, start, K * sizeof(int)); for (long i = 0; i < N; i++) idx[at[a[i].c]++] = (int)i;
        for (long c = 0; c < K; c++) { long n = start[c + 1] - start[c]; const int *id = idx + start[c];
            if (bt >= 0) for (long i = 0; i < n; i++) { const P *z = a + id[i]; double *m = mom + 5 * (bt * K + c); m[0] += 1; m[1] += z->vx; m[2] += z->vy; m[3] += z->vx * z->vx + z->vy * z->vy + z->vz * z->vz; m[4] += z->e; }
            if (n < 2) continue; cc[c] += .5 * n * (n - 1) * Wt * Km * dt / area[c]; long k = (long)cc[c]; cc[c] -= k;
            for (; k > 0; k--) { long i = (long)(U() * n), j = (long)(U() * (n - 1)); if (j >= i) j++; pairs += collide(a + id[i], a + id[j]); } }
        if (bt >= 0) Nsum += N;
    }
    info[0] = Nsum / (steps - skip); info[1] = pairs; info[2] = inelastic; free(a); free(start); free(at); free(idx); free(carry); free(cc); return N;
}
/* N molecules between x = 0 and L (n: density [1/m^3]), K cells. v0w, v1w: walls sqrt(2kT/m); negative: specular. Start: translation at vt, rotation at sqrt(er).
   heat (batches, 4): translational and rotational energy given to wall 0, to wall 1, per molecule-weight; mom (batches, K, 5) as above; time (steps, 3): sum v^2, sum e, collisions so far. */
long box(long seed, long steps, long skip, double dt, long N, double n, double L, long K, double v0w, double v1w, double vt, double er, long n_, double l_, double d_, const double *t_, double al, double ph, long batches, double *heat, double *mom, double *time)
{
    start_random(seed); set(n_, l_, d_, t_, al, ph); P *a = malloc(N * sizeof(P)); int *start = malloc((K + 1) * sizeof(int)), *at = malloc(K * sizeof(int)), *idx = malloc(N * sizeof(int)); double *cc = calloc(K, sizeof(double)), Wt = n * L / N, V = L / K, pairs = 0;
    for (long i = 0; i < N; i++) { P *z = a + i; z->x = L * U(); z->vx = vt * G(); z->vy = vt * G(); z->vz = vt * G(); z->e = -er * log(U()); }
    for (long st = 0; st < steps; st++) { long bt = st < skip ? -1 : (st - skip) * batches / (steps - skip); double S = 0, R = 0;
        for (long i = 0; i < N; i++) { P *z = a + i; double left = dt;
            while (1) { double t = z->vx > 0 ? (L - z->x) / z->vx : z->vx < 0 ? -z->x / z->vx : 1e300; if (t >= left) { z->x += z->vx * left; break; }
                int w = z->vx > 0; left -= t; z->x = w ? L : 0; double vb = w ? v1w : v0w; if (vb < 0) { z->vx = -z->vx; continue; }
                double b0 = z->vx * z->vx + z->vy * z->vy + z->vz * z->vz, b1 = z->e; z->vx = (w ? -1 : 1) * vb * sqrt(-log(U())); z->vy = vb * G(); z->vz = vb * G(); z->e = -vb * vb * log(U());
                if (bt >= 0) { heat[4 * bt + 2 * w] += b0 - (z->vx * z->vx + z->vy * z->vy + z->vz * z->vz); heat[4 * bt + 2 * w + 1] += b1 - z->e; } }
            long c = (long)(z->x / V); z->c = c < 0 ? 0 : c >= K ? K - 1 : c; }
        memset(start, 0, (K + 1) * sizeof(int)); for (long i = 0; i < N; i++) start[a[i].c + 1]++; for (long c = 0; c < K; c++) start[c + 1] += start[c];
        memcpy(at, start, K * sizeof(int)); for (long i = 0; i < N; i++) idx[at[a[i].c]++] = (int)i;
        for (long c = 0; c < K; c++) { long m = start[c + 1] - start[c]; const int *id = idx + start[c];
            for (long i = 0; i < m; i++) { const P *z = a + id[i]; double v2 = z->vx * z->vx + z->vy * z->vy + z->vz * z->vz; S += v2; R += z->e; if (bt >= 0) { double *q = mom + 5 * (bt * K + c); q[0] += 1; q[1] += z->vx; q[2] += z->vy; q[3] += v2; q[4] += z->e; } }
            if (time) { time[3 * st] = S; time[3 * st + 1] = R; time[3 * st + 2] = pairs; }
            if (m < 2) continue; cc[c] += .5 * m * (m - 1) * Wt * Km * dt / V; long k = (long)cc[c]; cc[c] -= k;
            for (; k > 0; k--) { long i = (long)(U() * m), j = (long)(U() * (m - 1)); if (j >= i) j++; pairs += collide(a + id[i], a + id[j]); } } }
    free(a); free(start); free(at); free(idx); free(cc); return N;
}
