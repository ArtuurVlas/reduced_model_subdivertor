"""Box with cold gas (300 K, open on four sides) and a beam of hot GAS through the left side, against particle simulation, for the collision models; made for the choice between ES-BGK and Shakhov in the cold group.
Case, particle code and data (gas_beam_box.npz) are the reviewer's of the constructed solutions (claude_keep/reviewer/manufactured/: natural.py, box.c; Maxwell molecules, statistical error 0.03-0.05 %, finer steps and cells
change 0.06-0.15 %); the same case with finer particle runs is on av/manufactured (hot_beam_box.py). Not real D2.
Unit square; beam: 0.1 n0 at 8 T0 with 1.8 v0 ("8"), or at 3 T0 with 1.0 v0 ("3"). Kn = v0 / (BGK rate x L). Averages over 10 x 10 blocks; rms in % of the mean density, of sqrt(mean T), of the mean T.
Arguments: beam Kn model [cells per side, a multiple of 10] [2|1.4|one: factor between groups, or one hot group from 2.8 T0]; store: makes gas_beam_box.npz from the particle files.
Run from the root: python3 docs/research/reference_checks/gas_beam_box.py 8 1.0 "groups Shakhov" 20 2"""
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "published"))
from common import GROUPS, K_B, M_D2, MODELS, T1, V1, Grid, density, dvm, law, negative, solve_groups  # noqa: E402

BEAM = {"8": (.1, 8.0, 1.8), "3": (.1, 3.0, 1.0)}
SIDES = ("gateL", "gateR", "gateB", "gateT")


def store(folder="/scratch/leuven/380/vsc38070/claude_keep/reviewer/manufactured"):
    out = {}
    for beam, (nh, Th, Uh) in BEAM.items():
        for kn in ("10.0", "1.0", "0.3", "0.1"):
            F = []
            for f in sorted(Path(folder).glob(f"d_{kn}_{nh}_{Th}_{Uh}_150000_0.01_?.bin")):
                n, x, y, e = np.fromfile(f).reshape(50, 50, 6)[..., :4].reshape(10, 5, 10, 5, 4).mean((1, 3)).transpose(2, 0, 1)              # n, n ux, n uy, n v^2 in n0, v0
                F.append([n, x / n, y / n, 2 / 3 * (e / n - (x**2 + y**2) / n**2)])
            if F:
                out[f"{beam}_{kn}"], out[f"{beam}_{kn}_error"] = np.mean(F, 0), np.std(F, 0, ddof=1) / len(F)**.5
    np.savez(HERE / "gas_beam_box.npz", **out)
    print({k: v.shape for k, v in out.items()})


def run(beam, Kn, model, m=20, groups="2", D=24):
    x = np.linspace(0, 1, m + 1)
    g = Grid(x, x, lambda x, y: True, lambda x, y, nx, ny: (SIDES[0 if nx < 0 else 1 if nx else 2 if ny < 0 else 3],) * 2, D)
    n0, (nh, Th, Uh) = density(1 / Kn), BEAM[beam]
    gates = {k: [{"n": n0, "T": T1}] for k in SIDES}
    gates["gateL"].append({"n": nh * n0, "T": Th * T1, "V": np.array([Uh * V1, 0, 0])})
    kw = dict(absorbance={k: 1 - 1e-9 for k in SIDES}, T_reflect={k: T1 for k in SIDES}, D=D, S=28, mesh=g.mesh)
    if model in GROUPS:
        s = solve_groups(model, gates, 1.0, S_hot=28, **(dict(limits=[2.8]) if groups == "one" else dict(ratio=2.0 if groups == "2" else 2**.5)), **kw)
    else:
        s = dvm.solve(None, None, gates, rate=law(1.0), tol=1e-6, T_max=11 * T1, accelerate=True, prandtl=MODELS[model]["prandtl"], es=MODELS[model].get("es", False), **kw)
    return g, s, n0


def compare(g, s, n0, beam, Kn):
    a, k, c = g.mesh.area, g.first, M_D2 / (3 * K_B)
    cell = lambda f: (f[k] * a[k] + f[k + 1] * a[k + 1]).reshape(10, k.shape[0] // 10, 10, -1).sum((1, 3)).T * 100         # [x][y]
    n, u = s["n"] / n0, s["u"]
    N, X, Y = cell(n), cell(n * u[:, 0]), cell(n * u[:, 1])
    X, Y, E = X / N, Y / N, cell(n * (s["T"] + c * (u**2).sum(1))) / N
    mine, ref = np.array([N, X / V1, Y / V1, (E - c * (X**2 + Y**2)) / T1]), np.load(HERE / "gas_beam_box.npz")[f"{beam}_{Kn}"]
    n, T = ref[0].mean(), (ref[0] * ref[3]).mean() / ref[0].mean()
    d = 100 * (mine - ref) / np.array([n, T**.5, T**.5, T])[:, None, None]
    return {q: [round(float(np.sqrt((v**2).mean())), 3), round(float(np.abs(v).max()), 3), round(float(v.mean()), 3)] for q, v in zip(("n", "ux", "uy", "T"), d)}


if __name__ == "__main__":
    if sys.argv[1] == "store":
        sys.exit(store())
    beam, Kn, model = sys.argv[1:4]
    m, how = int(sys.argv[4]) if len(sys.argv) > 4 else 20, sys.argv[5] if len(sys.argv) > 5 else "2"
    t = time.time()
    g, s, n0 = run(beam, float(Kn), model, m, how)
    print(json.dumps(dict(case=f"{beam}_{Kn}", model=model + ("" if how == "2" or model not in GROUPS else " " + how), m=m, cells=g.mesh.K, balance=round(float(s["balance"]), 6), negative=negative(s) if "Shakhov" in model else None, seconds=round(time.time() - t, 1), rms_max_mean_percent=compare(g, s, n0, beam, Kn))), flush=True)
