"""Errors of collisions/dvm.py against a chosen exact solution (collisions/manufactured.py), against mesh, directions and speeds. One JSON line per run.
Arguments: output file, then what to run: space | plain | angle | speed | walls | shapes | start."""
import json, sys, time, warnings
from pathlib import Path
import numpy as np
W = Path(__file__).resolve().parents[3]; sys.path.insert(0, str(W))
from collisions import dvm, manufactured as mm
from radiosity.geometry import load_geometry
from radiosity.mesh import build_mesh
N0, T0 = 1e19, 300.0
MODELS = {"BGK": {}, "Shakhov": {"prandtl": 2 / 3}, "ES-BGK": {"prandtl": 2 / 3, "es": True}}
base = {}


def mesh(level, D, geo="square", h=0.25):
    if geo not in base:
        P, X, t, _ = build_mesh(mm.square() if geo == "square" else load_geometry(str(W / "geometries" / (geo + ".toml"))), h)
        base[geo] = X, t, P
    X, t, P = mm.refine(*base[geo], level)
    return dvm.Mesh(X, t, P, D)


def run(what, level, Kn, model, D=24, S=20, geo="square", h=0.25, L=1.0, acc=True, tol=1e-8, **kw):
    m, f, t = mesh(level, D, geo, h), mm.two_streams(L), time.time()
    head = dict(what=what, geo=geo, model=model, Kn=Kn, level=level, K=m.K, h=float(np.sqrt(m.area.mean()) / L), D=D, S=S, acc=acc, **{k: list(v) for k, v in kw.items() if k == "walls"})
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s = mm.solve(f, m, Kn, L, accelerate=acc, tol=tol, S=S, **MODELS[model], **kw)
    except RuntimeError as x:
        out.write(json.dumps({**head, "failed": str(x)}) + "\n"); out.flush(); return
    out.write(json.dumps({**head, "time": round(time.time() - t, 1), "sweeps": s["sweeps"], "estimate": s["history"][-1], "error": mm.errors(s, f, N0, T0)}) + "\n"); out.flush()
    return s


if __name__ == "__main__":
    out = open(sys.argv[1], "a")
    for what in sys.argv[2:]:
        if what == "space":
            for model in MODELS:
                for Kn in (10, 1, 0.1, 0.01):
                    for level in range(5):
                        run(what, level, Kn, model)
        if what == "deep":                                              # does the order at Kn 0.01 reach 2 when the cells get smaller than the free path?
            for level in range(6):
                run(what, level, 0.01, "BGK", D=8, S=12)
        if what == "plain":
            for model in MODELS:
                for Kn, tol in ((10, 1e-8), (1, 1e-8), (0.1, 1e-8), (0.01, 1e-7)):
                    run(what, 2, Kn, model, acc=False, tol=tol, D=12)
                    run(what, 2, Kn, model, acc=True, tol=tol, D=12)
        if what == "angle":
            for model in MODELS:
                for D in (2, 3, 4, 5, 6, 8, 12, 24):
                    run(what, 3, 1, model, D=D)
        if what == "speed":
            for model in MODELS:
                for S in (4, 6, 8, 10, 12, 16, 20, 28):
                    run(what, 3, 1, model, S=S, D=12)
        if what == "walls":
            for Kn in (10, 1, 0.1):
                for level in range(5):
                    run(what, level, Kn, "ES-BGK", D=96, S=16, walls=("bottom", "right", "left"))
                for D in (6, 12, 24, 48):
                    run(what, 4, Kn, "ES-BGK", D=D, S=16, walls=("bottom", "right", "left"))
        if what == "shapes":
            for geo, h, L in (("step", 0.1, 0.4), ("jt60sa_subdivertor", 0.06, 0.6)):
                for Kn in (1, 0.1):
                    for level in range(4):
                        run(what, level, Kn, "ES-BGK", geo=geo, h=h, L=L, D=16, S=16)
        if what == "start":                                             # from a uniform gas at rest, that knows nothing of the answer
            for model in MODELS:
                for Kn in (1, 0.1):                                     # at 0.01 this start is too far off: Newton stops with an error
                    m = mesh(2, 12)
                    x = np.concatenate([np.tile([1.6, 0, 0, 0, 0, 0], 3 * m.K), *([np.tile([0.8, 0, 0.8], 3 * m.K)] if model == "ES-BGK" else []), np.zeros(m.B)])
                    a = run(what, 2, Kn, model, D=12)
                    b = run(what + " uniform", 2, Kn, model, D=12, start={"x": x})
                    if a and b:
                        print(what, model, Kn, "largest difference in n, T:", np.abs(a["n"] / b["n"] - 1).max(), np.abs(a["T"] / b["T"] - 1).max(), "sweeps", a["sweeps"], b["sweeps"], flush=True)
