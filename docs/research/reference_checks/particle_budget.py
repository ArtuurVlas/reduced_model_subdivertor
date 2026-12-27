"""Particle budget of D averaged over the printed steps (TALLY=1 or b2mndr_tally 1), in A. budget.py <run.log> [first step] [last step]
plasma: sources from EIRENE + core - flux to walls and targets - unsolved = stored;  neutrals: walls + puff - sources = left through the pump (compare with pumped).  Regions of the faces: matched to b2fplasma of a run."""
import re, sys
import numpy as np
e = 1.602176634e-19; PUFF = 1.6e22 * e
a = int(sys.argv[2]) if len(sys.argv) > 2 else 5; b = int(sys.argv[3]) if len(sys.argv) > 3 else None
T = {k: [] for k in ("b2stbr_sna_reg", "resco_reg", "nareg", "fnareg")}
for l in open(sys.argv[1], errors="replace"):
    k = l[:15].split(" ")[0]
    if k in T: T[k].append([float(x) for x in re.findall(r"[-+]?\d\.\d+E[-+]\d+", l)])
N = min(map(len, T.values())); T = {k: np.array(v[:N]) for k, v in T.items()}; f = T["fnareg"][:, 14:] * e
s = T["b2stbr_sna_reg"][:, 5] * e; r = T["resco_reg"][:, 5] * e; n = T["nareg"][:, 5]; core = f[:, 8]; w = -f[:, 1] + f[:, 4] - f[:, 7] - f[:, 9] + f[:, 11:].sum(1)
def mean(x):
    x = x[a:b]; k = max(1, len(x) // 10); y = x[:len(x) // k * k].reshape(k, -1) if 0 else np.array([q.mean() for q in np.array_split(x, 10)]); return "%.0f +- %.0f" % (x.mean(), y.std(ddof=1) / 10 ** .5)
print(sys.argv[1].split("/")[-2], "steps", a, "-", b or N, "| fed in %.0f" % (PUFF + core[a:b].mean()))
print("  sources", mean(s), "| walls", mean(w), "| core in", mean(core), "| unsolved", mean(r), "| stored", mean(s + core - w - r), "| neutrals gone (walls + puff - sources)", mean(w + PUFF - s), "| content %.4f -> %.4f e21" % (n[a] / 1e21, n[a:b][-1] / 1e21))
