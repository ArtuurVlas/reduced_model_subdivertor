/* What collisions between the groups of two gases make (see collisions/atomgroups.py): the particles of mass m, in groups by temperature.
   A particle of mass m meets one of mass M. Scattering even in all directions, one rate per pair of groups. The products in Fourier form: Bobylev & Gamba, J. Stat. Phys. 124 (2006) 497, section 2,
   split by s, evenly spread between 0 and 1. a = M / (m + M), b = 1 - a:
     alpha = b - a + 2 a s, gamma = 2 a (1 - s), beta = 4 a^2 s (1 - s), D = velocity of m - velocity of M
     velocity     alpha u + gamma U
     temperature  T + 4 a b (1 - s) (T_M - T)
     variance     (alpha^2 - beta / 2) dev + (gamma^2 - beta / 2) dev_M + beta (|D|^2 - D D) / 2, next to k / m times the temperature
     heat         alpha (alpha^2 + beta) heat + gamma (gamma^2 + beta) heat_M + 3 beta (alpha dev - gamma dev_M) D
   For equal masses these are the equations of groups.exchange.
   Which group: by the mean energy of the product seen from the flow u0 of the coldest gas, as a temperature: T + m |velocity - u0|^2 / 3 k, a straight line in s, also with beta |D|^2 of the variance. A stream keeps
   its group as long as it keeps its energy; gas that flows along with the coldest gas counts by its temperature (docs/research/2026-12-28-atoms-groups-design.md). Without flow: by temperature alone, the rule of groups.exchange. */
#include <math.h>

static inline double clip(double x) { return x < 0 ? 0 : x > 1 ? 1 : x; }

/* A groups of the particles that are followed, B groups of the partner, G groups to put the products in; K cells. kbm = k / m of the followed ones, a as above.
   rate (A,B,K): collisions per second and volume. extra (A,B,K,4) or NULL: added at every s to the shares of dev, dev_M, heat, heat_M.
   n not needed: rate has it. u (.,K,2), T (.,K), dev (.,K,3), heat (.,K,2). T0 (K), limits (G-1) in units of T0, widths (G).
   flow (K,2) or NULL: u0.
   Added to num (G,K), mom (G,K,2), sec (G,K,4), third (G,K,2) as in groups.exchange. */
void products(long K, long A, long B, long G, double a, double kbm, const double *rate, const double *extra, const double *u, const double *T, const double *dev, const double *heat,
              const double *U, const double *TM, const double *Dev, const double *Heat, const double *T0, const double *flow, const double *limits, const double *widths, double *num, double *mom, double *sec, double *third)
{
    const double b = 1 - a, x = 1 / sqrt(3);
#pragma omp parallel for schedule(static)
    for (long c = 0; c < K; c++) for (long i = 0; i < A; i++) for (long j = 0; j < B; j++) {
        const long I = i * K + c, J = j * K + c, IJ = (i * B + j) * K + c;
        const double r = rate[IJ]; if (r <= 0) continue;
        const double ux = u[2 * I], uy = u[2 * I + 1], Dx = ux - U[2 * J], Dy = uy - U[2 * J + 1], D2 = Dx * Dx + Dy * Dy, d = T[I] - TM[J];
        const double *e = extra ? extra + 4 * IJ : 0, *v = dev + 3 * I, *V = Dev + 3 * J, *h = heat + 2 * I, *H = Heat + 2 * J;
        double gap = 4 * a * b * d, middle = T[I] - gap / 2;
        if (flow) {
            const double wx = ux - flow[2 * c], wy = uy - flow[2 * c + 1], ox = wx - 2 * a * Dx, oy = wy - 2 * a * Dy;       /* at s = 1 and at s = 0 */
            const double most = T[I] + (wx * wx + wy * wy) / (3 * kbm), other = T[I] - gap + (ox * ox + oy * oy) / (3 * kbm);
            gap = most - other; middle = (most + other) / 2;
        }
        long g = 0; while (g < G - 1 && limits[g] < middle / T0[c]) g++;
        const double least = (sqrt(widths[g]) - 1 / sqrt(widths[g])) * middle, wide = gap > 0 ? fmax(gap, least) : -fmax(-gap, least);
        for (g = 0; g < G; g++) {
            double lo = g ? clip((T0[c] * limits[g - 1] - middle) / wide + .5) : gap > 0 ? 0 : 1, hi = g < G - 1 ? clip((T0[c] * limits[g] - middle) / wide + .5) : gap > 0 ? 1 : 0;
            if (lo > hi) { double t = lo; lo = hi; hi = t; }
            if (hi <= lo) continue;
            const long O = g * K + c; const double w = r * (hi - lo) / 2;
            for (int p = -1; p < 2; p += 2) {
                const double s = (lo + hi) / 2 + p * x * (hi - lo) / 2, al = b - a + 2 * a * s, ga = 2 * a * (1 - s), be = 4 * a * a * s * (1 - s);
                const double vx = al * ux - ga * (Dx - ux), vy = al * uy - ga * (Dy - uy);
                const double iso = kbm * (T[I] - 4 * a * b * (1 - s) * d) + be * D2 / 3;                                 /* with the trace of the last term of the variance */
                const double f = al * al - be / 2 + (e ? e[0] : 0), F = ga * ga - be / 2 + (e ? e[1] : 0);
                const double xx = f * v[0] + F * V[0] + be * (D2 - Dx * Dx) / 2 - be * D2 / 3, xy = f * v[1] + F * V[1] - be * Dx * Dy / 2, yy = f * v[2] + F * V[2] + be * (D2 - Dy * Dy) / 2 - be * D2 / 3;
                const double k = al * (al * al + be) + (e ? e[2] : 0), Q = ga * (ga * ga + be) + (e ? e[3] : 0);
                const double sx = al * v[0] - ga * V[0], sy = al * v[1] - ga * V[1], sz = al * v[2] - ga * V[2];
                const double hx = k * h[0] + Q * H[0] + 3 * be * (sx * Dx + sy * Dy), hy = k * h[1] + Q * H[1] + 3 * be * (sy * Dx + sz * Dy);
                const double cxx = xx + iso, cyy = yy + iso, v2 = vx * vx + vy * vy;
                num[O] += w; mom[2 * O] += w * vx; mom[2 * O + 1] += w * vy;
                double *q = sec + 4 * O; q[0] += w * (vx * vx + cxx); q[1] += w * (vx * vy + xy); q[2] += w * (vy * vy + cyy); q[3] += w * (iso - xx - yy);
                third[2 * O] += w * (vx * (v2 + 3 * iso) + 2 * (cxx * vx + xy * vy) + hx); third[2 * O + 1] += w * (vy * (v2 + 3 * iso) + 2 * (xy * vx + cyy * vy) + hy);
            }
        }
    }
}
