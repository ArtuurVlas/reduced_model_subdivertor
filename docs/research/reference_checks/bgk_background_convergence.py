"""Has the BGK background of an EIRENE run stopped changing? Uses only what run.log prints per iteration (read as a stream).
Use: python3 bgk_background_convergence.py [-v] [skip=20] <case folder> ...
Per iteration: pumped and gate fractions; RESDEN / RESENE = sum over cells of |background used - field produced| (density, energy density);
RATM = the same difference for momentum, times the collision rate, with sign, so its running sum is the history of the gas momentum;
density in 7 cells (the spectra). Fit: see fit(). Without skip= the number of iterations left out follows from the fit.
tau = 1 + 2 sum(autocorrelation); error of the mean = scatter * sqrt(tau / N)."""
import sys, numpy as np
from scipy.optimize import least_squares

def read(folder):
    """List with one dict per EIRENE iteration."""
    its, cur, flux, cell, molecule = [], {"flux": {}, "cell": {}}, False, None, False
    for l in open(folder.rstrip("/") + "/run.log", errors="replace"):
        if "SPECTRUM CALCULATED FOR CELL" in l: cell, molecule = int(l.split()[-1]), False
        elif "TYPE OF PARTICLE :" in l: molecule = "MOLECULE" in l
        elif "INTEGRAL OF SPECTRUM" in l and molecule: cur["cell"].setdefault(cell, float(l.split()[-1]))
        elif "SPECIES  PUMPED FLUX" in l: flux, cur["flux"] = True, {}
        elif flux:
            p = l.split()
            if len(p) == 3 and p[1] == "D2": cur["flux"][int(p[0])] = float(p[2])
            elif not p: flux = False
        elif "NINITL(ISTRA) SET TO" in l: cur["seed"] = int(l.split()[-1])
        elif l.startswith(" RATM ["): cur["ratm"] = [float(x) for x in l.split()[-3:]]
        elif l.startswith(" RATN [A]"): cur["ratn"] = float(l.split()[-1])
        elif "RESDEN: TOT" in l: cur["n"], cur["dn"] = [float(x) for x in l.split()[-3:-1]]
        elif "RESENE: TOT" in l: cur["e"], cur["de"] = [float(x) for x in l.split()[-3:-1]]
        elif "WRPLAM_SHRT called from MODBGK" in l: its.append(cur); cur = {"flux": {}, "cell": {}}
    return its

def series(its):
    F = np.array([[sum(v for k, v in i["flux"].items() if k < 100), i["flux"][104], i["flux"][105]] for i in its]); F /= F.sum(1)[:, None]
    n, e, dn, de = (np.array([i[k] for i in its]) for k in ("n", "e", "dn", "de")); m = -np.cumsum([i["ratm"] for i in its], 0)
    q = {"pumped": F[:, 0], "gate1": F[:, 1], "gate2": F[:, 2], "N": n / n[-1], "E/N [K]": e / n / 1.5 * 11604.518, "mom R": m[:, 0], "mom Z": m[:, 1]}
    for c in its[0]["cell"]:
        v = np.array([i["cell"][c] for i in its])
        if v.max() > 0: q["n(%d)" % c] = v / v[-1]
    return q, dn / n, de / e

def tau(w):
    """Integrated autocorrelation time, window 5 tau (Sokal), at least 1; corrected for the mean having been subtracted."""
    r = w - w.mean(); N = len(w); a = np.array([(r[:N - j] * r[j:]).sum() for j in range(N // 3)]) / (r * r).sum(); t = 1.
    for M in range(1, len(a)):
        t = 1 + 2 * a[1:M + 1].sum()
        if M >= 5 * max(t, 1): break
    return max(t, 1.) * (1 + (2 * M + 1) / N)

def fit(q, s0):
    """All series but E/N: mean + A r^k, or + A1 r1^k + A2 r2^k if that is clearly better (BIC, chi^2 halved because the noise is correlated); rates shared, from the second iteration on.
    Returns rates, their errors, limit and its error, and offset from the limit per iteration, for pumped, gate1, gate2."""
    names = [a for a in q if a[0] != "E"]; Y = np.array([q[a] for a in names]).T; sd = np.diff(Y[s0:], axis=0).std(0) / 2 ** .5; Y = Y[1:] / sd; t = np.arange(len(Y)); best = None
    X = lambda p: np.stack([np.ones(len(t))] + [a ** t for a in p], 1)
    res = lambda p: (X(p) @ np.linalg.lstsq(X(p), Y, rcond=None)[0] - Y).ravel()
    for starts in (([.2], [.5], [.8]), ([.2, .6], [.5, .85], [.6, .95])):
        r = min((least_squares(res, p0, bounds=(0, .985)) for p0 in starts), key=lambda r: r.cost); bic = 2 * r.cost / 2 + len(r.x) * (len(names) + 1) * np.log(Y.size)
        if best is None or bic < best[0]: best = bic, r
    r = best[1]; o = np.argsort(r.x); x = X(r.x); c = np.linalg.lstsq(x, Y, rcond=None)[0]; e = np.linalg.inv(x.T @ x)[0, 0] ** .5
    return r.x[o], np.sqrt(np.diag(np.linalg.pinv(r.jac.T @ r.jac)))[o], c[0, :3] * sd[:3], e * sd[:3], (x[:, 1:] @ c[1:, :3]) * sd[:3]

if __name__ == "__main__":
    verbose = "-v" in sys.argv; SKIP = next((int(a[5:]) for a in sys.argv if a.startswith("skip=")), 0)
    for d in [a for a in sys.argv[1:] if a != "-v" and "skip=" not in a]:
        its = read(d); q, L1n, L1e = series(its); N = len(its); seeds = [i["seed"] % 10000 for i in its]
        rn = np.array([i["ratn"] for i in its]); n = np.array([i["n"] for i in its]); s0 = max(12, N // 5)
        print("== %s: %d iterations, distinct seeds %d, correlation of RATN with N(k-1)-N(k) %.3f" % (d.rstrip("/").split("/")[-1], N, len(set(seeds)), np.corrcoef(rn[2:], n[1:-1] - n[2:])[0, 1]))
        for name, L in (("RESDEN", L1n), ("RESENE", L1e)):
            t = L[s0:]; h = len(t) // 2
            print("  %s/total, first: %s | after %d: median %.2e, halves %.2e %.2e, last %.2e" % (name, " ".join("%.1e" % x for x in L[1:11]), s0, np.median(t), np.median(t[:h]), np.median(t[h:]), L[-1]))
        rates, er, limit, el, off = fit(q, s0); three = [q[a] for a in ("pumped", "gate1", "gate2")]
        print("  decay per iteration of what is left from the start: %s; limit of the fit %s +- %s" % (", ".join("%.2f +- %.2f" % x for x in zip(rates, er)), limit.round(5), el.round(5)))
        for k0 in range(3, N - 8):
            if all(abs(off[k0 - 1:, i].mean()) < .2 * v[k0:].std() / (N - k0) ** .5 for i, v in enumerate(three)): break
        print("  offset of pumped/gate1/gate2 at iteration 5, 10, 20, last: %s; mean after leaving out %d is free of it (< 0.2 error)" % (" ".join(str((off[min(j, N) - 2] * 1e5).round(1)) for j in (5, 10, 20, N)) + " x1e-5", k0))
        if SKIP: k0 = SKIP
        for name in q:
            if name[0] == "n" and not verbose: continue
            x = q[name][k0:]; M = len(x); sd = x.std(ddof=1); t = tau(x); err = sd * np.sqrt(t / M); b = 5 if M < 100 else 10; nb = M // b
            be = x[M - nb * b:].reshape(nb, b).mean(1).std(ddof=1) / nb ** .5 if nb > 2 else np.nan
            k = np.arange(M) - (M - 1) / 2; sl = (k @ x) / (k @ k); ds = sl * M; de_ = sd / np.sqrt(k @ k) * M * np.sqrt(t)
            print("  %-8s from %3d: mean %.5g  scatter %.2g  rho1 %5.2f tau %.1f  error %.2g (blocks of %d: %.2g)  drift over the rest %.2g +- %.2g (%.1f sigma)" % (name, k0, x.mean(), sd, np.corrcoef(x[:-1], x[1:])[0, 1], t, err, b, be, ds, de_, ds / de_))
