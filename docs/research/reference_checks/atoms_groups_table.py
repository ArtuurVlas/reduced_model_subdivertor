"""Table of what atoms_groups_cases.py wrote: python3 docs/research/reference_checks/atoms_groups_table.py <folder> [ways, default now,2t,2]
each cell: without groups / products sorted by temperature alone / products sorted by energy (as the code is), in % of the particle simulation. Averages without box:none, none_fixed and mine1_only_dd2, as in the first version of the note."""
import json, sys
import numpy as np
folder, ways = sys.argv[1], (sys.argv[2:] or ["now,2t,2"])[0].split(","); sys.argv = sys.argv[:1]
sys.path.insert(0, "docs/research/reference_checks"); from atoms_groups_cases import ALL, NEW, REVIEW
cols = ["pumped", "D pumped", "n D", "n D2", "T D", "T D2", "rms n D", "rms n D2"]; seen = {}
print("| case | " + " | ".join(cols) + " | noise pumped | time [s] |\n|" + "---|" * (len(cols) + 3))
for name in ALL + NEW + REVIEW:
    try: x = [json.load(open(f"{folder}/{name.replace(':', '_')}_{h}.json")) for h in ways]
    except FileNotFoundError as e: print("missing:", e.filename, file=sys.stderr); continue
    print(f"| {name} | " + " | ".join(" / ".join(f"{y[c]:.1f}" if c.startswith("rms") else f"{y[c]:+.1f}" for y in x) for c in cols) + f" | {x[0]['pumped +-']:.2f} | " + " / ".join(f"{y['time']:.0f}" for y in x) + " |")
    if "none" not in name and "only" not in name: seen[name] = [[y[c] for c in cols] + [y["time"]] for y in x]
for what, names in (("before the review", ALL + NEW), ("new after the review", REVIEW), ("all", ALL + NEW + REVIEW)):
    x = np.abs([seen[n] for n in names if n in seen])
    if len(x):
        for word, y in (("mean size", np.nanmean(x, 0)), ("largest", np.nanmax(x, 0))): print(f"{what}, {len(x)} cases, {word}:", ", ".join(f"{c} " + " / ".join(f"{v:.2f}" for v in z) for c, z in zip(cols + ["time"], y.T)))
