/* Particle simulation (DSMC) of the box of hot_beam_box.py: unit square, all four sides open to cold gas at rest (n = T = 1), on the left also a hot beam. Maxwell molecules that scatter
   evenly in all directions; every molecule collides K n = 2 n / Kn times per unit of time. Units: length L, speed v0 = sqrt(2 k T0 / m), density n0.
   Incoming gas: strips outside the walls are filled anew in every step with the gas outside; what flies through a side comes in. No formula for the flux is needed.
   Collisions: all molecules of a cell in random pairs, every pair collides with a probability (Nanbu 1980, Babovsky 1986).
   arguments: Kn dt cells particles(for density 1) warm steps n_hot T_hot U_hot seed output; output: 100 x 6 doubles, blocks of 0.1 x 0.1: n, n ux, n uy, n v^2, collisions per time, 0 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef struct { double x, y, v[3]; } P;
static uint64_t s[4];
static inline uint64_t rot(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline double U(void) {                                      /* xoshiro256+ */
    uint64_t r = s[0] + s[3], t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rot(s[3], 45);
    return ((r >> 11) + 0.5) / 9007199254740992.0;
}
static inline double N(void) {                                      /* exp(-v^2): variance 1/2 */
    static double keep; static int have;
    if (have) { have = 0; return keep; }
    double a, b, r;
    do { a = 2 * U() - 1; b = 2 * U() - 1; r = a * a + b * b; } while (r >= 1);
    r = sqrt(-log(r) / r); keep = b * r; have = 1;
    return a * r;
}
int main(int argc, char **a) {
    if (argc != 12) return 2;
    double Kn = atof(a[1]), dt = atof(a[2]), nh = atof(a[7]), Th = atof(a[8]), Uh = atof(a[9]);
    int G = atoi(a[3]); long np = atol(a[4]), warm = atol(a[5]), steps = atol(a[6]), n = np, cap = 4 * np, cells = (long)G * G;
    uint64_t z = strtoull(a[10], 0, 10) * 0x9E3779B97F4A7C15ULL + 12345;
    for (int i = 0; i < 4; i++) { z += 0x9E3779B97F4A7C15ULL; uint64_t q = z; q = (q ^ (q >> 30)) * 0xBF58476D1CE4E5B9ULL; q = (q ^ (q >> 27)) * 0x94D049BB133111EBULL; s[i] = q ^ (q >> 31); }
    P *p = malloc(cap * sizeof(P)), *p2 = malloc(cap * sizeof(P));
    long *at = malloc((cells + 1) * sizeof(long)), *pos = malloc(cells * sizeof(long)), taken = 0;
    double acc[100][6]; memset(acc, 0, sizeof acc);
    for (long i = 0; i < n; i++) p[i] = (P){U(), U(), {N(), N(), N()}};
    for (long t = 0; t < warm + steps; t++) {
        for (long i = 0; i < n;) {
            p[i].x += p[i].v[0] * dt; p[i].y += p[i].v[1] * dt;
            if (p[i].x <= 0 || p[i].x >= 1 || p[i].y <= 0 || p[i].y >= 1) p[i] = p[--n]; else i++;
        }
        for (int g = 0; g < 5; g++) {                               /* four sides, then the beam at the left */
            double d = g < 4 ? 1 : nh, th = sqrt(g < 4 ? 1 : Th), u = g < 4 ? 0 : Uh, deep = dt * (u + 5.5 * th), wide = dt * 5.5 * th;
            double want = d * np * deep * (1 + 2 * wide); long m = want; m += U() < want - m;
            for (long i = 0; i < m; i++) {                          /* in: distance to the wall, speed towards it; along: place and speed along it */
                double in = -deep * U(), vin = u + th * N(), hit;
                if (in + vin * dt <= 0) continue;
                double along = -wide + (1 + 2 * wide) * U(), va = th * N(), vz = th * N();
                hit = along - va * in / vin;                        /* through this side? */
                if (hit <= 0 || hit >= 1) continue;
                in += vin * dt; along += va * dt;
                if (in >= 1 || along <= 0 || along >= 1) continue;
                if (n >= cap) return 3;
                p[n++] = g == 0 || g == 4 ? (P){in, along, {vin, va, vz}} : g == 1 ? (P){1 - in, along, {-vin, va, vz}} : g == 2 ? (P){along, in, {va, vin, vz}} : (P){along, 1 - in, {va, -vin, vz}};
            }
        }
        memset(at, 0, (cells + 1) * sizeof(long));
        #define CELL(q) ((long)((q).x * G) * G + (long)((q).y * G))
        for (long i = 0; i < n; i++) at[CELL(p[i]) + 1]++;
        for (long k = 0; k < cells; k++) at[k + 1] += at[k];
        memcpy(pos, at, cells * sizeof(long));
        for (long i = 0; i < n; i++) p2[pos[CELL(p[i])]++] = p[i];
        P *swap = p; p = p2; p2 = swap;
        for (long k = 0; k < cells; k++) {
            long m = at[k + 1] - at[k]; P *q = p + at[k];
            if (m < 2) continue;
            for (long i = m - 1; i > 0; i--) { long j = U() * (i + 1); P h = q[i]; q[i] = q[j]; q[j] = h; }
            double chance = 0.5 * m * (m - 1) * 2 / Kn * cells / np * dt / (m / 2);         /* the right mean number of collisions, also for few molecules */
            if (chance > 1) return 4;
            for (long i = 0; i + 1 < m; i += 2) if (U() < chance) {
                P *b = q + i, *c = q + i + 1; double g = 0;
                for (int l = 0; l < 3; l++) g += (b->v[l] - c->v[l]) * (b->v[l] - c->v[l]);
                double w = 2 * U() - 1, r = sqrt(1 - w * w), f = 2 * M_PI * U(), e[3] = {r * cos(f), r * sin(f), w};
                g = sqrt(g) / 2; taken += t >= warm;
                for (int l = 0; l < 3; l++) { double h = (b->v[l] + c->v[l]) / 2; b->v[l] = h + g * e[l]; c->v[l] = h - g * e[l]; }
            }
        }
        if (t >= warm && t % 2 == 0) for (long i = 0; i < n; i++) {
            double *r = acc[(int)(p[i].x * 10) * 10 + (int)(p[i].y * 10)], *v = p[i].v;
            r[0]++; r[1] += v[0]; r[2] += v[1]; r[3] += v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        }
    }
    for (int k = 0; k < 100; k++) { for (int l = 0; l < 4; l++) acc[k][l] *= 100.0 / np / ((steps + 1) / 2); acc[k][4] = taken / (steps * dt) / np; }
    FILE *o = fopen(a[11], "wb"); fwrite(acc, 8, 600, o); fclose(o);
    return 0;
}
