"""Temperature groups (collisions/groups.py) against chosen exact solutions, one JSON line per run.
own         their own collision terms as source, real D2 rates, cold and hot gas that both vary in space: does the code solve its equations?
boltzmann   case hot of manufactured_boltzmann.py with the exact collision integral, Maxwell molecules, hot gas in group 1
Arguments: output file, then own | boltzmann, then for boltzmann the mesh levels (default 2 3)."""
import json, sys, time, warnings
from pathlib import Path
import numpy as np
W = Path(__file__).resolve().parents[3]; sys.path.insert(0, str(W)); sys.path.insert(0, str(Path(__file__).parent))
from collisions import groups, manufactured as mm
from collisions.gas import rate_d2
from manufactured_study import T0, mesh
V0 = np.sqrt(2 * mm.K_B * T0 / mm.M_D2)


def pair():
    """Fixed before any error was seen, 2026-12-26"""
    p = np.pi
    return [mm.Mixture(lambda x, y: (1 + 0.5 * np.sin(p * x) * np.cos(p * y), 0.3 + 0.2 * y, 0.2 - 0.3 * x, 1 + 0.3 * x)),
            mm.Mixture(lambda x, y: (0.2 + 0.1 * np.cos(p * (x - y)), 0.8 + 0 * x, -0.4 + 0.5 * x, 6 - 1.5 * y))]


def group_errors(s, chosen, n0):
    """rms error of density, flow and temperature of every group (relative; flow in v0), averages per triangle"""
    m, out = s["mesh"], {}
    X, A = np.einsum("qi,kix->kqx", mm.POINTS, m.xy[m.tri]), m.area / m.area.sum()
    for k, f in enumerate(chosen):
        n, u, T, *_ = f.moments(X[..., 0], X[..., 1])
        N, U = n @ mm.WEIGHTS, np.einsum("kq,kqx,q->kx", n, u, mm.WEIGHTS)
        U /= N[:, None]
        t = (n * (T + 2 / 3 * (u**2).sum(-1))) @ mm.WEIGHTS / N - 2 / 3 * (U**2).sum(1)
        rms = lambda e: float(np.sqrt(A @ e**2))
        out.update({f"n{k}": rms(s["state"][0][k] / n0 / N - 1), f"ux{k}": rms(s["state"][1][k, :, 0] / V0 - U[:, 0]), f"uy{k}": rms(s["state"][1][k, :, 1] / V0 - U[:, 1]), f"T{k}": rms(s["state"][2][k] / T0 / t - 1)})
    return out


def total_errors(s, chosen, n0):
    """as errors(...) in collisions/manufactured.py, averages per triangle of all groups together: rms, largest"""
    m = s["mesh"]
    X, A = np.einsum("qi,kix->kqx", mm.POINTS, m.xy[m.tri]), m.area / m.area.sum()
    n, u, T, *_ = mm.Sum(chosen).moments(X[..., 0], X[..., 1])
    N = n @ mm.WEIGHTS
    U = np.einsum("kq,kqx,q->kx", n, u, mm.WEIGHTS) / N[:, None]
    t = (n * (T + 2 / 3 * (u**2).sum(-1))) @ mm.WEIGHTS / N - 2 / 3 * (U**2).sum(1)
    Tm = A @ (N * t) / (A @ N)
    e = {"mean n": (s["n"] / n0 - N) / (A @ N), "mean ux": (s["u"][:, 0] / V0 - U[:, 0]) / Tm**0.5, "mean uy": (s["u"][:, 1] / V0 - U[:, 1]) / Tm**0.5, "mean T": (s["T"] / T0 - t) / Tm}
    return {k: (float(np.sqrt(A @ v**2)), float(np.abs(v).max())) for k, v in e.items()}


def scaled(s, factor):
    """The result as start for a density that is factor times larger"""
    n, *rest = s["state"]
    return {**s, "state": (n * factor, *rest)}


if __name__ == "__main__":
    out = open(sys.argv[1], "a")
    note = lambda **r: (out.write(json.dumps(r) + "\n"), out.flush(), print({k: v for k, v in r.items() if k != "what"}, flush=True))
    warnings.simplefilter("ignore")
    if "own" in sys.argv[2:]:
        limits, chosen = np.array([2.5]), pair()
        terms = mm.group_terms(chosen, limits)
        for level in range(4):
            m, s = mesh(level, 12), None
            for Kn in (10, 1, 0.4, 0.2, 0.1):                       # each starts from the one before
                n0, t = V0 / (Kn * rate_d2(T0)), time.time()
                try:
                    s = mm.solve_groups(chosen, terms, m, limits, n0, S=16, S_hot=24, tol=1e-6, rate=rate_d2, start=s and scaled(s, n0 / before))
                except RuntimeError as x:
                    note(what="own", Kn=Kn, K=m.K, failed=str(x)); break
                before = n0
                note(what="own", Kn=Kn, K=m.K, h=float(np.sqrt(m.area.mean())), time=round(time.time() - t, 1), rounds=s["rounds"], error=group_errors(s, chosen, n0))
    if "boltzmann" in sys.argv[2:]:
        from manufactured_boltzmann import case
        n0 = 1e19
        limits, last = np.array([2.8]), {}                          # case opening: beam of 0.6 T0 (1.03 T0 with its drift), so everything is in group 0 and it is ES-BGK alone
        for Kn in (10, 1, 0.4, 0.2, 0.1):                           # each starts from the one before
            both, T_max, S = case("hot", Kn)
            K = 2 * V0 / (Kn * n0)                                  # the density stays, the rate changes. Maxwell molecules: one rate for all
            groups.pair_rate, groups.self_rate = (lambda T, slip: np.full(np.shape(T), K)), (lambda T: np.full(np.shape(T), K / 2))
            chosen = [mm.Fixed(lambda x, y, i=i: (both.densities(x, y)[i],), p) for i, p in enumerate(both.same)]
            for level in [int(a) for a in sys.argv if a in "123"] or (2, 3):
                m = mesh(level, 16)
                for source, terms in (("Boltzmann", mm.group_boltzmann(chosen, limits)), ("own", mm.group_terms(chosen, limits))):
                    head, t = dict(what="boltzmann", case="hot", Kn=Kn, level=level, source_from=source), time.time()
                    try:
                        s = mm.solve_groups(chosen, terms, m, limits, n0, S=S, S_hot=S, tol=1e-6, rate=K / 2, start=last.get((level, source)))
                        last[level, source] = s
                        note(**head, time=round(time.time() - t, 1), rounds=s["rounds"], error=total_errors(s, chosen, n0), groups=group_errors(s, chosen, n0))
                    except RuntimeError as x:
                        note(**head, failed=str(x))
