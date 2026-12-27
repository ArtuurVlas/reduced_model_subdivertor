"""How far are BGK, Shakhov and ES-BGK from the Boltzmann equation (Maxwell molecules)? Cases with a chosen exact solution, the source made with the exact collision integral
(collisions/manufactured.py). A perfect collision model would return the chosen fields. One JSON line per run. The cases were fixed (committed) before any error was seen.
near     two Maxwellians that differ little: near equilibrium
opening  cold gas with a beam that comes in through an opening at x = 0, spreads and dies out over the distance after which its molecules collide
hot      the same with 10 % hot gas (8 times the temperature)
bkw      the exact solution of Bobylev / Krook & Wu with parameters that vary in space: no stress and heat flux of its own
shock    shock wave of Mach 2, oblique: the solution of Mott-Smith (1951, from memory; derivation in shock()), which satisfies mass, momentum, energy and one more moment equation without
         a source, so what the source adds is small: the most realistic of these
Arguments: output file, then cases."""
import json, sys, time, warnings
from pathlib import Path
import numpy as np
W = Path(__file__).resolve().parents[3]; sys.path.insert(0, str(W)); sys.path.insert(0, str(Path(__file__).parent))
from collisions import manufactured as mm
from manufactured_study import MODELS, N0, T0, mesh


def beam(length):
    """1 at the middle of the opening; wider and weaker with x, gone after length"""
    return lambda x, y: np.exp(-x / length) * 0.15 / (0.15 + 0.4 * x) * np.exp(-((y - 0.5) / (0.15 + 0.4 * x))**2)


def shock(Kn, M=2.0, angle=np.pi / 6):
    """Mott-Smith: upstream and downstream Maxwellian, their shares follow from the balance of v_x^2 (x across the wave): d/dx sum a_k <v_x^3>_k = - rate (P_xx - p).
    With the share s of the upstream gas this is ds/dx = - s (1 - s) / width, so s = 1 / (1 + exp(x / width)). Units of the solver, upstream n = T = 1."""
    U1, r = M * np.sqrt(5 / 6), 4 * M**2 / (M**2 + 3)
    U2, T2 = U1 / r, (5 * M**2 - 1) * (M**2 + 3) / (16 * M**2)
    third = (U1**3 + 1.5 * U1) - r * (U2**3 + 1.5 * U2 * T2)
    width = third / (2 / 3 * r * (U1 - U2)**2) * Kn
    e = np.array([np.cos(angle), np.sin(angle)])
    s = lambda x, y: 1 / (1 + np.exp(((x - 0.5) * e[0] + (y - 0.5) * e[1]) / width))
    return mm.Fixed(lambda x, y: (s(x, y), r * (1 - s(x, y))), (*(U1 * e), 1.0), (*(U2 * e), T2))


def case(name, Kn):
    """chosen solution, T_max, speeds"""
    p = np.pi
    if name == "near":
        return mm.Fixed(lambda x, y: (1 + 0.3 * np.sin(p * x) * np.cos(p * y), 0.8 + 0.3 * np.cos(p * (x - y))), (0.1, 0.0, 1.0), (-0.1, 0.1, 1.15)), 1.2, 16
    if name == "opening":
        b = beam(0.4 * Kn)
        return mm.Fixed(lambda x, y: (0.5 + 0.3 * x, b(x, y)), (0.0, 0.0, 1.0), (0.8, 0.0, 0.6)), 1.5, 20
    if name == "hot":
        b = beam(0.9 * Kn)
        return mm.Fixed(lambda x, y: (1 + 0.3 * x, 0.1 * b(x, y)), (0.0, 0.0, 1.0), (1.8, 0.0, 8.0)), 10.0, 28
    if name == "bkw":
        return mm.BKW(lambda x, y: (1 + 0.5 * np.sin(p * x) * np.cos(p * y), 0.3 + 0.2 * y, 0.2 - 0.3 * x, 1 + 0.3 * x, 0.8 + 0.19 * np.cos(p * x) * np.cos(p * y))), 1.6, 20
    return shock(Kn), 4.0, 28


def shares(chosen, Kn, T_max, S):
    """Mean over space of int |S| dv / int |v . grad f| dv, and the same for |collision term|: 0 for a real solution of the Boltzmann equation; and the part of S that is negative"""
    from collisions import dvm
    m, rate = mesh(2, 12), np.sqrt(2 * mm.K_B * T0 / mm.M_D2) / (Kn * N0)
    c, q, ref = dvm.speeds(S, T_max)
    x, y = m.xy[m.tri].mean(1).T
    col = chosen.boltzmann(x, y, N0, T0, rate)
    a = np.zeros(4)
    for ex, ey in zip(m.ex, m.ey):
        flow = chosen.f(x + 1e-30j * ex, y + 1e-30j * ey, ex, ey, c, ref)[0].imag / 1e-30 * c
        C = col(ex, ey, c, ref)[0]
        s = flow - C
        a += [(np.abs(v) @ q) @ m.area for v in (s, flow, C, np.minimum(s, 0))]
    return dict(source=a[0] / a[1], collisions=a[2] / a[1], negative=a[3] / a[0])


if __name__ == "__main__":
    out = open(sys.argv[1], "a")
    for name in sys.argv[2:]:
        for Kn in (0.3, 0.1) if name == "shock" else (10, 1, 0.1):
            chosen, T_max, S = case(name, Kn)
            head = dict(case=name, Kn=Kn, **shares(chosen, Kn, T_max, S))
            print(head, flush=True)
            true_rate = np.sqrt(2 * mm.K_B * T0 / mm.M_D2) / (Kn * N0)
            runs = [(model, level, "Boltzmann") for model in MODELS for level in (3, 4)] + [("ES-BGK", 3, "own"), ("ES-BGK", 4, "own"), ("none", 3, "Boltzmann")]
            for model, level, source in runs:
                m, t = mesh(level, 16), time.time()
                kw = dict(accelerate=True, tol=1e-7, S=S, T_max=T_max, **MODELS.get(model, {}))
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")
                        if model == "none":         # the same source without any collisions: how much do collisions matter in this case?
                            kw.update(collisions=lambda x, y, n0, T0, rate: chosen.boltzmann(x, y, n0, T0, true_rate))
                        elif source == "Boltzmann":
                            kw.update(collisions=chosen.boltzmann)
                        s = mm.solve(chosen, m, np.inf if model == "none" else Kn, 1.0, **kw)
                    line = dict(time=round(time.time() - t, 1), sweeps=s["sweeps"], error=mm.errors(s, chosen, N0, T0))
                    np.savez(Path(sys.argv[1]).with_name(f"{name}_{Kn}_{model}_{level}_{source}.npz"), x=s["x"][:18 * m.K], n=s["n"], u=s["u"], T=s["T"], xy=m.xy, tri=m.tri)
                except RuntimeError as x:
                    line = dict(failed=str(x))
                out.write(json.dumps({**head, "model": model, "level": level, "source_from": source, **line}) + "\n"); out.flush()
                print(name, Kn, model, level, source, line.get("failed") or {k: f"{line['error'][k][0]:.2e}" for k in ("mean n", "mean ux", "mean uy", "mean T", "Pxy", "Qx")}, flush=True)
