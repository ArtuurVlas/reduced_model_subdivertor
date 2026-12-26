"""A uniform mixture of D and D2 at different temperatures and speeds comes to rest: exchange of momentum and energy of collisions/atoms.py (Pair and after) against a particle simulation
with the same cross sections (pairs drawn at random, even scattering). The first change is exact in theory when neither gas drifts: both start as Maxwellians. With a drift
of 3 km/s the model exchanges 1.8 % too much momentum (6 % for hard spheres; found by the reviewer). Later the simulated gases are no longer Maxwellians.
Run from the root: python3 docs/research/reference_checks/atoms_relax.py"""
import sys
import numpy as np
sys.path.insert(0, ".")
from collisions import atoms, gas
from collisions.atoms import M_D, M_D2, CROSS_OWN, CROSS_PAIR
from radiosity.constants import K_B

RATE = [atoms.speed_rate(CROSS_OWN, M_D / 2), atoms.speed_rate(CROSS_PAIR["phelps"], M_D * 2 / 3), gas.speed_rate]


def model(n, T, U, times):
    """Temperatures (2, times) and speeds along x of D and D2, from the pair collisions alone."""
    R = atoms.Rates("real"); n = np.array(n); m = np.array([M_D, M_D2]); T, u, out, t, dt = np.array(T, float), np.array([[U, 0.0], [0.0, 0.0]]), [], 0.0, times[-1] / 4000
    def change(T, u):
        z = np.zeros((1, 3)); du, dT = [], []
        for k, (r, w, t, *_) in enumerate(R.meet(*((n[k:k + 1], u[k:k + 1], T[k:k + 1], z, z[:, :2]) for k in (0, 1)))):
            du.append(r[0] * (w[0] - u[k])); dT.append(r[0] * (t[0] - T[k] + m[k] / (3 * K_B) * ((w[0] - u[k])**2).sum()))
        return np.array(dT), np.array(du)
    for x in times:
        while t < x - 1e-12 * times[-1]:
            h = min(dt, x - t); a, b = change(T, u); c, d = change(T + h * a / 2, u + h * b / 2); T, u, t = T + h * c, u + h * d, t + h
        out.append((T.copy(), u[:, 0].copy()))
    return np.array([o[0] for o in out]).T, np.array([o[1] for o in out]).T


def particles(n, T, U, times, N=400_000, seed=1, own=True):
    r = np.random.default_rng(seed); m = np.array([M_D, M_D2]); total = sum(n); num = [int(N * x / total) for x in n]; W = total / N          # per volume
    v = [r.normal(size=(num[k], 3)) * np.sqrt(K_B * T[k] / m[k]) for k in (0, 1)]; v[0][:, 0] += U; out, t = [], 0.0
    g = np.geomspace(100, 1e6, 3000); top = [f(g).max() for f in RATE]; dt = 0.02 / (total * max(top))
    def hit(a, b, i, j, kind, share):
        d = a[i] - b[j]; s = np.sqrt((d**2).sum(1)); ok = r.random(len(i)) * top[kind] < RATE[kind](s); i, j, d, s = i[ok], j[ok], d[ok], s[ok]
        e = r.normal(size=(len(i), 3)); e *= (s / np.sqrt((e**2).sum(1)))[:, None]; a[i] += share * (e - d); b[j] -= (1 - share) * (e - d)
    for x in times:
        while t < x - 1e-9 * times[-1]:
            h = min(dt, x - t); t += h
            for A, B in ((0, 1), (0, 0), (1, 1))[:3 if own else 1]:
                kind = A + B; pairs = num[A] * num[B] * (0.5 if A == B else 1) * W * top[kind] * h; k = int(pairs + r.random())
                if A != B: hit(v[0], v[1], r.permutation(num[0])[:k], r.permutation(num[1])[:k], kind, M_D2 / (M_D + M_D2))
                else: p = r.permutation(num[A])[:2 * k]; hit(v[A], v[A], p[:k], p[k:], kind, 0.5)
        u = [x.mean(0) for x in v]; out.append(([m[k] / (3 * K_B) * ((v[k] - u[k])**2).sum(1).mean() for k in (0, 1)], [y[0] for y in u]))
    return np.array([o[0] for o in out]).T, np.array([o[1] for o in out]).T


if __name__ == "__main__":
    for name, n, T, U in (("D 1 eV, D2 300 K", (1e19, 1e19), (11600., 300.), 0.0), ("D 5 eV, few, D2 300 K", (2e18, 1e19), (58000., 300.), 0.0), ("D 600 K, D2 300 K, D flows 3 km/s", (1e19, 1e19), (600., 300.), 3000.0)):
        R = atoms.Rates("real"); x = R.meet.momentum(K_B * (T[0] / M_D + T[1] / M_D2), U**2); tau = 1 / (x * sum(n)); times = tau * np.array([0.1, 0.3, 1, 3])
        a, b = model(n, T, U, times), particles(n, T, U, times)
        print(name + ": time in free flights | T of D, T of D2 [K], model / particles" + (" | speed of D" if U else ""))
        for i, t in enumerate(times / tau): print(f"   {t:.1f}  D {a[0][0, i]:8.0f} / {b[0][0, i]:8.0f}   D2 {a[0][1, i]:7.0f} / {b[0][1, i]:7.0f}" + (f"   {a[1][0, i]:6.0f} / {b[1][0, i]:6.0f}" if U else ""), flush=True)
