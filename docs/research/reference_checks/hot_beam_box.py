"""Benchmark without any source: hot beam into cold gas, for the collision models, against particle simulation (hot_beam_box.c). The case is from the review of the constructed solutions.
Unit square, all four sides open to cold gas at rest (n0, T0 = 300 K). Through the left side also a hot beam: 0.1 n0, 8 T0, 1.8 v0 to the right, v0 = sqrt(2 k T0 / m).
Maxwell molecules: every molecule collides 2 n / (Kn n0) times per L / v0, evenly in all directions; Kn = v0 / (BGK rate x L), as in collisions/manufactured.py. Not real D2.
Fields: averages over 10 x 10 blocks of density, flow and temperature. Stored in tests/data/hot_beam_box.json with their statistical error (one standard deviation).
Arguments: run DIR | checks DIR | store DIR | compare DIR OTHER | models [Kn ...] | mesh"""
import json, subprocess, sys, time, warnings
from pathlib import Path
import numpy as np
W = Path(__file__).resolve().parents[3]; sys.path.insert(0, str(W))
from collisions import dvm, groups, manufactured as mm
from radiosity.mesh import build_mesh
STORE = W / "tests/data/hot_beam_box.json"
T0, N0, KNS, BEAM = 300.0, 1e19, (10.0, 1.0, 0.3, 0.1), (0.1, 8.0, 1.8)
V0 = np.sqrt(2 * mm.K_B * T0 / mm.M_D2)
SIDES = ("gateB", "gateR", "gateT", "gateL")
FINE = dict(dt=0.005, cells=100, particles=400000, warm=2000, steps=20000)
DENSE = dict(FINE, dt=0.0025, warm=4000, steps=40000)          # Kn 0.1: the error goes with the time step, 0.4 % at 0.01, 0.12 % at 0.005, about 0.12 % left at 0.0025
FOR = {10.0: FINE, 1.0: FINE, 0.3: FINE, 0.1: DENSE}
STEP = {10.0: 0.05, 1.0: 0.05, 0.3: 0.05, 0.1: 0.15}            # what the checks leave possible besides the statistical error, density and temperature [%]; Kn 1 itself not checked
COARSE, CELLS = dict(FINE, dt=0.01, warm=1000, steps=10000), dict(FINE, cells=50)
CHECKS = [(0.1, "dt 0.01", COARSE, 4, DENSE), (0.1, "dt 0.005", FINE, 0, DENSE), (0.1, "cells x 2", CELLS, 4, FINE), (0.1, "particles / 4", dict(FINE, particles=100000, steps=80000), 4, FINE),
          (0.1, "cells / 2, particles x 4", dict(dt=0.0025, cells=200, particles=1600000, warm=4000, steps=20000), 2, DENSE)]
CHECKS += [(Kn, name, other, 4, FINE) for Kn in (10.0, 0.3) for name, other in (("dt 0.01", COARSE), ("cells x 2", CELLS))]


def particles(folder, Kn, seeds, dt, cells, particles, warm, steps):
    """Fields (seeds, 4, 10, 10): n, ux, uy, T; runs what is not there yet"""
    folder, out = Path(folder), []
    folder.mkdir(parents=True, exist_ok=True)
    if not (folder / "box").exists():
        subprocess.run(["gcc", "-O3", "-march=native", "-o", folder / "box", Path(__file__).with_suffix(".c"), "-lm"], check=True)
    for seed in seeds:
        f = folder / f"{Kn}_{dt}_{cells}_{particles}_{steps}_{seed}.bin"
        if not f.exists():
            subprocess.run([folder / "box", *map(str, (Kn, dt, cells, particles, warm, steps, *BEAM, seed)), f], check=True)
        n, a, b, e = np.fromfile(f).reshape(100, 6)[:, :4].T
        out.append(np.stack([n, a / n, b / n, 2 / 3 * (e / n - (a**2 + b**2) / n**2)]).reshape(4, 10, 10))
    return np.array(out)


def mean(F):
    return F.mean(0), F.std(0, ddof=1) / len(F)**0.5


def reference(Kn):
    d = json.loads(STORE.read_text())["Kn"][str(float(Kn))]
    return np.array(d["fields"]), np.array(d["error"])


def blocks(mesh, n, u, T):
    """Averages over the 10 x 10 blocks from averages per triangle (square cut in triangles that do not cross the blocks only on fine meshes: 50 x 50 points)"""
    x = (np.arange(50) + 0.5) / 50
    pts = np.stack(np.meshgrid(x, x, indexing="ij"), -1).reshape(-1, 2)
    A, B, C = (mesh.xy[mesh.tri[:, i]] for i in range(3))
    d = (B[:, 1] - C[:, 1]) * (A[:, 0] - C[:, 0]) + (C[:, 0] - B[:, 0]) * (A[:, 1] - C[:, 1])
    dx, dy = pts[:, None, 0] - C[:, 0], pts[:, None, 1] - C[:, 1]
    p, q = ((B[:, 1] - C[:, 1]) * dx + (C[:, 0] - B[:, 0]) * dy) / d, ((C[:, 1] - A[:, 1]) * dx + (A[:, 0] - C[:, 0]) * dy) / d
    k = np.stack([p, q, 1 - p - q], -1).min(-1).argmax(1)
    n, u = n / N0, u / V0
    F = np.stack([n, n * u[:, 0], n * u[:, 1], n * (1.5 * T / T0 + (u**2).sum(1))])[:, k]
    n, a, b, e = F.reshape(4, 10, 5, 10, 5).mean((2, 4))
    return np.stack([n, a / n, b / n, 2 / 3 * (e / n - (a**2 + b**2) / n**2)])


def difference(F, ref):
    """rms in %: density and temperature relative to their mean, flow to sqrt(mean T)"""
    n, T = ref[0].mean(), (ref[0] * ref[3]).mean() / ref[0].mean()
    return 100 * np.sqrt(((F - ref)**2).mean((1, 2))) / [n, T**0.5, T**0.5, T]


def model(name, Kn, level=2, D=24, S=28, **kw):
    """name: none, BGK, Shakhov, ES-BGK, or groups with kw limits=... or ratio=..."""
    geo = {**mm.square(), "edge_segment": list(SIDES), "roles": {k: "gate" for k in SIDES}}
    panels, nodes, triangles, _ = build_mesh(geo, 0.25)
    a, b, c = mm.refine(nodes, triangles, panels, level)
    mesh = dvm.Mesh(a, b, c, D)
    gates = {k: [{"n": N0, "T": T0}] for k in SIDES}
    gates["gateL"].append({"n": BEAM[0] * N0, "T": BEAM[1] * T0, "V": (BEAM[2] * V0, 0, 0)})
    kw.update(mesh=mesh, D=D, S=S, absorbance={k: 1 - 1e-9 for k in SIDES}, T_reflect={k: T0 for k in SIDES})
    K = 2 * V0 / (Kn * N0)
    if name == "groups":
        old = groups.pair_rate, groups.self_rate
        try:
            groups.pair_rate, groups.self_rate = (lambda T, slip: np.full(np.shape(T), K)), (lambda T: np.full(np.shape(T), K / 2))
            s = groups.solve(None, None, gates, S_hot=S, rate=K / 2, **{"tol": 1e-5, **kw})
        finally:
            groups.pair_rate, groups.self_rate = old
    else:
        s = dvm.solve(None, None, gates, T_max=11 * T0, rate=0 if name == "none" else K / 2, accelerate=True, tol=1e-6, **{"none": {}, "BGK": {}, "Shakhov": dict(prandtl=2 / 3), "ES-BGK": dict(prandtl=2 / 3, es=True)}[name], **kw)
    return blocks(mesh, s["n"], s["u"], s["T"]), s


if __name__ == "__main__":
    what, arg = sys.argv[1], sys.argv[2:]
    show = lambda v: " / ".join(f"{x:.3f}" for x in v)
    if what in ("run", "store"):
        found = {Kn: mean(particles(arg[0], Kn, range(1, 7), **FOR[Kn])) for Kn in KNS}
        for Kn, (m, e) in found.items():
            print(f"Kn {Kn}: mean n {m[0].mean():.4f}, statistical error [%] n / ux / uy / T:", show(difference(m + e, m)), flush=True)
    if what == "store":
        STORE.write_text(json.dumps({"case": __doc__.split("Arguments")[0].strip(), "order": "fields[n, ux, uy, T][x][y]", "units": "n0, v0, v0, T0", "runs": 6, "step_error": "density and temperature [%], from the checks, not in error",
                                     "Kn": {str(Kn): {"fields": m.round(6).tolist(), "error": e.round(6).tolist(), "step_error": STEP[Kn], "particles": FOR[Kn]} for Kn, (m, e) in found.items()}}))
    if what == "checks":
        for Kn, name, other, runs, base in CHECKS:
            m, e = mean(particles(arg[0], Kn, range(1, 7), **base))
            k, f = mean(particles(arg[0], Kn, range(11, 11 + runs) if runs else range(1, 7), **other))
            print(f"Kn {Kn}, {name}: rms difference [%] n / ux / uy / T:", show(difference(k, m)), "| expected from chance:", show(difference(m + np.hypot(e, f), m)), "| mean difference n, T:", show(100 * (k - m).mean((1, 2))[[0, 3]] / m.mean((1, 2))[[0, 3]]), flush=True)
    if what == "compare":                          # particle simulation of the reviewer: 2500 cells x (n, n ux, n uy, n v^2, ..)
        for Kn in KNS:
            m, e = reference(Kn)
            a = np.array([np.fromfile(f).reshape(50, 50, 6).reshape(10, 5, 10, 5, 6).mean((1, 3)) for f in sorted(Path(arg[0]).glob(f"d_{Kn}_0.1_8.0_1.8_150000_0.01_?.bin"))])
            n, x, y, v = np.moveaxis(a[..., :4], -1, 0)
            k, f = mean(np.stack([n, x / n, y / n, 2 / 3 * (v / n - (x**2 + y**2) / n**2)], 1))
            print(f"Kn {Kn}: reviewer's code against this one [%] n / ux / uy / T:", show(difference(k, m)), "| expected from chance:", show(difference(m + np.hypot(e, f), m)), flush=True)
    if what == "models":
        warnings.simplefilter("ignore")
        for Kn in map(float, arg or KNS):
            ref, e = reference(Kn)
            print(f"Kn {Kn}: rms error [%] n / ux / uy / T; statistical error of the reference", show(difference(ref + e, ref)), flush=True)
            for name, kw in (("none", {}), ("BGK", {}), ("Shakhov", {}), ("ES-BGK", {}), ("groups", dict(limits=[2.8])), ("groups", dict(ratio=2.0)), ("groups", dict(ratio=2**0.5))):
                t = time.time()
                try:
                    F, s = model(name, Kn, **kw)
                    print(f"  {name} {kw or ''}: {show(difference(F, ref))}  {time.time() - t:.0f} s", *([f"balance {np.nanmax(np.abs(s['group_balance'])):.0e} cut {s['cut_off'].max():.0e}"] if name == "groups" else []), flush=True)
                except RuntimeError as x:
                    print(f"  {name} {kw or ''}: failed: {x}", flush=True)
    if what == "mesh":                             # does the mesh of the solver matter? table: 672 triangles, 24 directions
        warnings.simplefilter("ignore")
        for Kn in (1.0, 0.1):
            for name, kw in (("ES-BGK", {}), ("groups", dict(limits=[2.8]))):
                for level, D in ((2, 24), (3, 24), (2, 48)):
                    print(f"Kn {Kn} {name} level {level}, {D} directions:", show(difference(model(name, Kn, level=level, D=D, **kw)[0], reference(Kn)[0])), flush=True)
