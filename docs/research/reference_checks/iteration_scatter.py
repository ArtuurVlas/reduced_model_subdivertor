"""Fractions out per iteration, from the pumped flux tables in run.log: scatter between iterations = noise.
Use: python3 iteration_scatter.py <case folder> ... (surfaces: 58-65 pump, 104 gate 1, 105 gate 2)"""
import re, statistics as st, sys
SKIP = 10
for d in sys.argv[1:]:
    text = open(d.rstrip("/") + "/run.log").read()
    its = []
    for block in re.findall(r"NO\. SPECIES  PUMPED FLUX\n(.*?)PUMPED FLUX \(ATOMIC\) PER SPECIES", text, re.S):
        f = {int(a): float(b) for a, b in re.findall(r"^\s*(\d+)\s+D2\s+(\S+)", block, re.M)}
        if 104 in f:
            tot = sum(f.values()); its.append((sum(v for k, v in f.items() if k < 100) / tot, f[104] / tot, f[105] / tot))
    x = []
    for t in its:                      # a table can be printed more than once per iteration
        if not x or t != x[-1]: x.append(t)
    print(d.rstrip("/").split("/")[-1], "iterations", len(x), "of", len(its), "tables")
    if len(x) < 2 * SKIP: print("  too few iterations:", x); continue
    for i, name in enumerate(("pumped", "gate 1", "gate 2")):
        v = [t[i] for t in x]; w = v[SKIP:]; h = len(w) // 2; s = st.stdev(w)
        print("  %-7s mean %.5f  scatter per iteration %.5f  error of mean %.5f  first %s  last %.5f  drift %.5f"
              % (name, st.mean(w), s, s / len(w)**.5, " ".join("%.4f" % a for a in v[:4]), v[-1], st.mean(w[h:]) - st.mean(w[:h])))
