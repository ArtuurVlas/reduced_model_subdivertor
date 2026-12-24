/* Long characteristics on a triangle mesh: track laying and transport sweep (see collisions/moc.py).
   Build: gcc -O3 -march=native -ffast-math -fopenmp -shared -fPIC tracks.c -o _tracks.so -lm        */
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Tracks for one direction e = (ex, ey): lines with offset h = (j + 1/2) d, h = p . (-ey, ex).
   tri (K,3) counter-clockwise nodes; nb (K,3): neighbour across edge (i, i+1), or -1 - (boundary edge number).
   edge_tri, edge_loc (B): triangle and local edge of every boundary edge.
   Writes per track: entry edge, exit edge, start of its segments; per segment: cell, length.
   Returns the number of tracks, *nseg the number of segments; -1 if an array is too small, -2 if a walk fails. */
long lay_tracks(long B, const double *xy, const int *tri, const int *nb, const int *edge_tri, const int *edge_loc,
                double ex, double ey, double d, long max_tr, long max_seg,
                int *tr_in, int *tr_out, long *tr_start, int *seg_cell, double *seg_len, long *nseg, long max_steps)
{
    long nt = 0, ns = 0;
#define H(v) (-ey * xy[2 * (v)] + ex * xy[2 * (v) + 1])
#define S(v) (ex * xy[2 * (v)] + ey * xy[2 * (v) + 1])
    for (long b = 0; b < B; b++) {
        int t0 = edge_tri[b], l0 = edge_loc[b];
        int a = tri[3 * t0 + l0], c = tri[3 * t0 + (l0 + 1) % 3];
        double ha = H(a), hc = H(c);
        if (!(ha > hc)) continue;               /* gas is left of a->c: the line enters where h falls along the edge */
        long j0 = (long)ceil(hc / d - 0.5), j1 = (long)ceil(ha / d - 0.5);      /* hc <= (j+1/2) d < ha */
        for (long j = j0; j < j1; j++) {
            double h = (j + 0.5) * d;
            if (nt >= max_tr) return -1;
            tr_in[nt] = (int)b; tr_start[nt] = ns;
            int t = t0, l = l0;
            double s = S(a) + (S(c) - S(a)) * (ha - h) / (ha - hc);
            long step = 0;
            for (;;) {
                if (++step > max_steps) return -2;
                int w = tri[3 * t + (l + 2) % 3];
                double hw = H(w);               /* entry edge (u,v): h(v) <= h < h(u); out through (v,w) or (w,u) */
                int le = hw > h ? (l + 1) % 3 : (l + 2) % 3, p, q;
                p = tri[3 * t + le]; q = tri[3 * t + (le + 1) % 3];
                double hp = H(p), hq = H(q);
                double sn = S(p) + (S(q) - S(p)) * (h - hp) / (hq - hp);
                double len = sn - s;
                if (ns >= max_seg) return -1;
                seg_cell[ns] = t; seg_len[ns++] = len > 0 ? len : 0; s = sn;
                int n = nb[3 * t + le];
                if (n < 0) { tr_out[nt] = -1 - n; break; }
                l = -1;
                for (int k = 0; k < 3; k++) if (tri[3 * n + k] == q && tri[3 * n + (k + 1) % 3] == p) l = k;
                if (l < 0) return -2;
                t = n;
            }
            nt++;
        }
    }
    tr_start[nt] = ns; *nseg = ns;
    return nt;
}

/* One transport sweep along all tracks, forward and backward, for S speeds.
   seg_dir-ordered input: D line directions; tracks dir_tr[k] .. dir_tr[k+1]; cs, sn (D) direction.
   tau0 (segments): collision rate x length / v0. Speeds c (S), weights q (S) for int c exp(-c^2) F dc.
   Source per cell  src (K,4): n, n ux, n uy, n theta  (units n0, v0): linearised Maxwellian (full = 0), or the full one
   with n theta = n (T - 1) + 2/3 n u^2 (full = 1).
   Boundary emission per edge: em (B): density of the emitted Maxwellian at T0; emT (B) T_edge / T0.
   gin (B,2D,S) or NULL: extra prescribed incoming distribution.
   Out: mom (K,4) = sum over tracks of weight x (cell average of f x moments) (not yet divided by volume),
        arr (B): sum of w x arriving particle flux, arrE (B): energy (c^2 total) arriving,
        arrM (B,2): in-plane momentum (units v0) arriving; wtr (D): d x dphi.          */
void sweep(long K, long B, long D, long S, const long *dir_tr, const double *cs, const double *sn, const double *wtr,
           const int *tr_in, const int *tr_out, const long *tr_start, const int *seg_cell, const float *tau0, const float *seg_w,
           const double *c, const double *q, const double *src, const double *em, const double *emT, const double *gin,
           long full, double *mom, double *arr, double *arrE, double *arrM)
{
    memset(mom, 0, 4 * K * sizeof(double)); memset(arr, 0, B * sizeof(double)); memset(arrE, 0, B * sizeof(double)); memset(arrM, 0, 2 * B * sizeof(double));
#pragma omp parallel
    {
        double *m = calloc(4 * K, sizeof(double)), *ar = calloc(B, sizeof(double)), *aE = calloc(B, sizeof(double)), *aM = calloc(2 * B, sizeof(double));
        double ic[64], g[64], hh[64], c2[64], qc[64];
        for (long s = 0; s < S; s++) { ic[s] = 1 / c[s]; c2[s] = c[s] * c[s]; qc[s] = q[s] * c[s]; }
#pragma omp for schedule(dynamic, 1)
        for (long kk = 0; kk < 2 * D; kk++) {
            long k = kk % D; int back = kk >= D; double sg = back ? -1 : 1, ex = sg * cs[k], ey = sg * sn[k], W = wtr[k];
            for (long t = dir_tr[k]; t < dir_tr[k + 1]; t++) {
                int bi = back ? tr_out[t] : tr_in[t], bo = back ? tr_in[t] : tr_out[t];
                double b = 1 / emT[bi];
                for (long s = 0; s < S; s++) {
                    g[s] = em[bi] * b * exp((1 - b) * c2[s]); hh[s] = 0.5 * g[s] * emT[bi];
                    if (gin) { double x = gin[(bi * 2 * D + kk) * S + s]; g[s] += x; hh[s] += 0.5 * x; }
                }
                long i0 = tr_start[t], n = tr_start[t + 1] - i0;
                for (long r = 0; r < n; r++) {
                    long i = back ? i0 + n - 1 - r : i0 + r, j = seg_cell[i];
                    const double *x = src + 4 * j;
                    if (full) {
                        double n0 = x[0], ux = x[1] / n0, uy = x[2] / n0, T = 1 + x[3] / n0 - (ux * ux + uy * uy) / 1.5;
                        double a = ex * ux + ey * uy, b = 1 / T, pre = n0 * b * exp(-b * (ux * ux + uy * uy));
                        double t0 = tau0[i], wl = W * seg_w[i], A = 0, P = 0, En = 0;
#pragma omp simd reduction(+ : A, P, En)
                        for (long s = 0; s < S; s++) {
                            double ta = t0 * ic[s], eo = 1 - exp(-ta), av = ta > 1e-5 ? eo / ta : 1 - 0.5 * ta;
                            double Mg = pre * exp((1 - b) * c2[s] + 2 * b * a * c[s]), Mh = 0.5 * T * Mg;
                            double dg = g[s] - Mg, dh = hh[s] - Mh, fg = Mg + dg * av, fh = Mh + dh * av;
                            g[s] -= dg * eo; hh[s] -= dh * eo;
                            A += q[s] * fg; P += qc[s] * fg; En += q[s] * (c2[s] * fg + fh);
                        }
                        double *mj = m + 4 * j;
                        mj[0] += wl * A; mj[1] += wl * ex * P; mj[2] += wl * ey * P; mj[3] += wl * (En / 1.5 - A);
                        continue;
                    }
                    double dr = 2 * (ex * x[1] + ey * x[2]), t0 = tau0[i], wl = W * seg_w[i];
                    double A = 0, P = 0, En = 0;
#pragma omp simd reduction(+ : A, P, En)
                    for (long s = 0; s < S; s++) {
                        double ta = t0 * ic[s], eo = 1 - exp(-ta), av = ta > 1e-5 ? eo / ta : 1 - 0.5 * ta;
                        double Mg = x[0] + dr * c[s] + (c2[s] - 1) * x[3], Mh = 0.5 * (x[0] + dr * c[s] + c2[s] * x[3]);
                        double dg = g[s] - Mg, dh = hh[s] - Mh, fg = Mg + dg * av, fh = Mh + dh * av;
                        g[s] -= dg * eo; hh[s] -= dh * eo;
                        A += q[s] * fg; P += qc[s] * fg; En += q[s] * (c2[s] * fg + fh);
                    }
                    double *mj = m + 4 * j;
                    mj[0] += wl * A; mj[1] += wl * ex * P; mj[2] += wl * ey * P; mj[3] += wl * (En / 1.5 - A);
                }
                double A = 0, En = 0, P = 0;
                for (long s = 0; s < S; s++) { A += qc[s] * g[s]; P += qc[s] * c[s] * g[s]; En += qc[s] * (c2[s] * g[s] + hh[s]); }
                ar[bo] += W * A; aE[bo] += W * En; aM[2 * bo] += W * ex * P; aM[2 * bo + 1] += W * ey * P;
            }
        }
#pragma omp critical
        {
            for (long i = 0; i < 4 * K; i++) mom[i] += m[i];
            for (long i = 0; i < B; i++) { arr[i] += ar[i]; arrE[i] += aE[i]; arrM[2 * i] += aM[2 * i]; arrM[2 * i + 1] += aM[2 * i + 1]; }
        }
        free(m); free(ar); free(aE); free(aM);
    }
}
