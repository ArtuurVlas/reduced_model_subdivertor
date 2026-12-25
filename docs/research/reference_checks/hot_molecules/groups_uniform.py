"""Temperature groups in a uniform gas against particles with real pair collisions (Maxwell molecules, isotropic scattering: one collision per molecule and time unit).
Two ways to divide the products of a pair (spread evenly in temperature between the two partners, exact for Maxwell molecules):
  hats  over the two nearest fixed temperatures (first design, lev.py);  bins  each product to the group whose range it is in, the group keeps its own temperature.
Usage: groups_uniform.py <hot share> <T hot / T cold>"""
import sys
import numpy as np
x, Th = float(sys.argv[1]), float(sys.argv[2]); times = (.6, 2., 6., 15.)
def particles(N=1_000_000, p=.1, seed=1):
    r = np.random.default_rng(seed); v = r.normal(0, np.sqrt(.5), (N, 3)); k = int(round(x * N)); v[:k] *= np.sqrt(Th); out = []; t = 0
    while t < times[-1] - 1e-9:
        i = r.permutation(N).reshape(-1, 2); i = i[r.random(len(i)) < p]; a, b = v[i[:, 0]], v[i[:, 1]]; g = np.linalg.norm(a - b, axis=1); e = r.normal(size=(len(i), 3)); e *= (g / np.linalg.norm(e, axis=1))[:, None]
        v[i[:, 0]], v[i[:, 1]] = (a + b + e) / 2, (a + b - e) / 2; t += p
        if any(abs(t - q) < 1e-9 for q in times): c2 = (v**2).sum(1); out.append((np.sqrt(c2).mean(), (c2 > 6).mean(), (c2**2).mean()))
    return np.array(out)
def groups(ratio, way, dt=.01):
    N = int(np.ceil(np.log(Th) / np.log(ratio))) + 1; n, T = np.zeros(N + 1), np.ones(N + 1); T[1:] = ratio**np.arange(1., N + 1); j = min(N, int(round(np.log(Th) / np.log(ratio)))); n[0], n[j] = 1 - x, x; T[j] = Th; out = []; t = 0
    while t < times[-1] - 1e-9:
        A, B = np.zeros(N + 1), np.zeros(N + 1); L = T[0] * ratio**np.arange(N + 1.) if way == "bins" else np.r_[T[0], np.maximum(ratio**np.arange(1., N + 1), T[0] * 1.001)]
        for i in range(N + 1):
            A[i] += n[i]**2; B[i] += n[i]**2 * T[i]
            for k in range(i + 1, N + 1):
                if n[i] * n[k] < 1e-14: continue
                lo, hi = min(T[i], T[k]), max(T[i], T[k]) * (1 + 1e-9); R = 2 * n[i] * n[k]
                if way == "bins":
                    e = np.r_[0, L[1:] * ratio**-.5, 1e99]; a, b = np.clip(e[:-1], lo, hi), np.clip(e[1:], lo, hi); A += R * (b - a) / (hi - lo); B += R * (b**2 - a**2) / 2 / (hi - lo)
                else:
                    e = np.r_[-1e99, L[1:-1], 1e99]; a, b = np.clip(e[:-1], lo, hi), np.clip(e[1:], lo, hi); up = ((b - L[:-1])**2 - (a - L[:-1])**2) / 2 / np.diff(L); dn = (b - a) - up
                    for z, w in ((np.arange(1, N + 1), up), (np.arange(N), dn)): A[z] += R * w / (hi - lo); B[z] += R * w * L[z] / (hi - lo)
        m, E = n + dt * (A - n), n * T + dt * (B - n * T); T = np.where(m > 1e-14, E / np.maximum(m, 1e-300), T); n = m; t += dt
        if any(abs(t - q) < 1e-9 for q in times):
            from math import erfc, exp, sqrt, pi
            y = np.sqrt(6 / T); out.append(((n * np.sqrt(4 * T / pi)).sum(), sum(a * (erfc(z) + 2 / sqrt(pi) * z * exp(-z * z)) for a, z in zip(n, y)), (n * 3.75 * T**2).sum()))
    return np.array(out), n, T
P = np.array([particles(seed=s) for s in (1, 2)]); ref = P.mean(0); Tm = 1 - x + x * Th; print("hot share %g at %g x cold; after %s collisions per molecule. Particles: mean speed %s (+- %.4f); equilibrium %.4f; energy above 6 kTc %s" % (x, Th, times, ref[:, 0].round(4), abs(P[0, :, 0] - P[1, :, 0]).max() / 2, np.sqrt(4 * Tm / np.pi), ref[:, 1].round(5)))
bgk = [np.exp(-t / 1) for t in times]; print("  errors in %%: mean speed | share of fast molecules | mean of c^4")
for way in ("hats", "bins"):
    for ratio in (2., 2**.5):
        o, n, T = groups(ratio, way); e = 100 * (o / ref - 1); print("  %-5s factor %.2f: %s | %s | %s | energy %.6f cold share %.3f" % (way, ratio, e[:, 0].round(2), e[:, 1].round(1), e[:, 2].round(1), (n * T).sum() / Tm, n[0]))
