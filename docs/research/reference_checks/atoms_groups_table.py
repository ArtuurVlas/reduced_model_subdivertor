"""Table of what atoms_groups_cases.py wrote: python3 docs/research/reference_checks/atoms_groups_table.py <folder> <ratio>      each cell: without groups -> with groups, in % of the particle simulation"""
import glob, json, sys
import numpy as np
folder, ratio = sys.argv[1:3]; sys.argv = sys.argv[:1]
sys.path.insert(0, "docs/research/reference_checks"); from atoms_groups_cases import ALL, NEW
cols = ["pumped", "D pumped", "n D", "n D2", "T D", "T D2", "rms n D", "rms n D2"]; seen = []
print("| case | " + " | ".join(cols) + " | noise pumped | time [s] |\n|" + "---|" * (len(cols) + 3))
for name in ALL + NEW:
    try: a, b = (json.load(open(f"{folder}/{name.replace(':', '_')}_{h}.json")) for h in ("now", ratio))
    except FileNotFoundError: continue
    f = lambda c: f"{a[c]:.1f} -> {b[c]:.1f}" if c.startswith("rms") else f"{a[c]:+.1f} -> {b[c]:+.1f}"
    print(f"| {name} | " + " | ".join(f(c) for c in cols) + f" | {a['pumped +-']:.2f} | {a['time']:.0f} -> {b['time']:.0f} |")
    if "none" not in name and "only" not in name: seen.append([[x[c] for c in cols] + [x["time"]] for x in (a, b)])
x = np.abs(seen); print("mean size over", len(x), "cases with collisions:", ", ".join(f"{c} {p:.2f} -> {q:.2f}" for c, p, q in zip(cols + ["time"], *x.mean(0)))); print("largest:", ", ".join(f"{c} {p:.1f} -> {q:.1f}" for c, p, q in zip(cols + ["time"], *x.max(0))))
