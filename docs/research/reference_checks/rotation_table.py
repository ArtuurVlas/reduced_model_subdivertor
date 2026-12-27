"""Table of rotation_dsmc.py: what rotation changes, in % of the run without exchange (Z = inf: the motion of a gas without rotation), error bars one standard deviation of the mean.
Usage: rotation_table.py runs.jsonl [chi]     Runs of the same case with other seeds are averaged."""
import json, sys
from collections import defaultdict
import numpy as np
D = defaultdict(list)
for x in map(json.loads, open(sys.argv[1])): D[x["case"], x["Kn"], x["h"], x["Z"], x["rot"]].append(x)
def get(k, q):
    v = np.array([x[q] for x in D[k]]); w = 1 / v[:, 1]**2; return (w * v[:, 0]).sum() / w.sum(), w.sum()**-.5
def ratio(a, b): return 100 * (a[0] / b[0] - 1), 100 * np.hypot(a[1] / b[0], b[1] * a[0] / b[0]**2)
base = {k[:3]: k for k in D if k[3] == "inf"}
for k in sorted(base, key=lambda k: (k[0], -k[1], -k[2])):
    b = base[k]; r = D[b][0]; heat = lambda key, part: tuple(np.array(get(key, "heat_walls_" + part)))
    print("\n%s Kn %g, %g mm: pumped %.5f+-%.5f, gates %.4f %.4f, n %.3e, T %.1f K, heat to walls %.3f (translation) + %.3f (rotation) kT300 per molecule; balance %.4f, %.0f per cell, %.0f s" % (*k[:2], k[2] * 1e3, *get(b, "pumped"), get(b, "gate1")[0], get(b, "gate2")[0], get(b, "n")[0], get(b, "T_trans")[0], heat(b, "t")[0], heat(b, "r")[0], r["balance"], r["per_cell"], r["time"]))
    for key in sorted((x for x in D if x[:3] == k and x[3] != "inf"), key=lambda x: (x[3], x[4]), reverse=True):
        s = "  Z %-4s rotation in: %-4s" % (key[3], key[4])
        for q in ("pumped", "gate1", "gate2", "n", "T_trans"): s += "  %s %+.2f+-%.2f" % (q, *ratio(get(key, q), get(b, q)))
        t, ro, t0 = heat(key, "t"), heat(key, "r"), heat(b, "t"); s += "  heat %.3f + %.3f" % (t[0], ro[0])
        if abs(t0[0]) > .5: s += " (translation %+.1f+-%.1f)" % ratio(t, t0)
        print(s + "  T_rot %.1f" % get(key, "T_rot")[0])
