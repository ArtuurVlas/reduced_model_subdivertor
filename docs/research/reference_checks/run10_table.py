"""Table of a series of run10_loop.sh: EIRENE alone against EIRENE + our solver, +- from the scatter between the repeats. Usage: run10_table.py <folder> [<log of another loop series in it>]"""
import glob, json, re, sys
import numpy as np
F = sys.argv[1].rstrip("/"); log = open(F + ".log").read()
m = lambda c, t: np.array([[float(v) for v in x] for x in re.findall(r"model \(collisions: %s\): .*?pumped ([\d.]+), up ([\d.]+) ([\d.]+); pumped ([\d.e+]+)" % c, t)])
load = lambda n: [json.load(open(f)) for f in sorted(glob.glob(F + "/" + n + "[0-9]/alone.json"))]
A = {}
for n in ("open", "none", "plate"):
    d = load(n)
    if n == "open": d = [json.load(open(F + "/open%d/alone.json" % k)) for k in range(1, 20) if glob.glob(F + "/open%d/alone.json" % k)]
    if d: A["EIRENE alone" + {"open": "", "none": ", no D2-D2", "plate": ", with the plate"}[n]] = np.array([[*x["shares"], x["shares"][0] * x["source"], x["source"], *x["down"], x["n"], x["T"]] for x in d])
for c in ("eirene", "none", "real"):
    x = m(c, log)
    if len(x): A["loop, " + c if c != "none" else "our solver, none, same input as loop"] = x
if len(sys.argv) > 2: A["loop, real (own rounds)"] = m("real", open(sys.argv[2]).read())
for n, x in A.items():
    e = x.std(0, ddof=1) / len(x)**.5 if len(x) > 1 else 0 * x[0]; print("%-40s n %d  " % (n, len(x)) + "  ".join("%.5g +- %.2g" % v for v in zip(x.mean(0), e)))
a, b = A["EIRENE alone"], A["loop, eirene"]; k = min(len(a), len(b)); r = 100 * (b[:k, :4] / a[:k, :4] - 1); print("loop / EIRENE alone - 1, pairs [%]: ", r.mean(0).round(2), "+-", (r.std(0, ddof=1) / k**.5).round(2), "\n", r.round(2))
