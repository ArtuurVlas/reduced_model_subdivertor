"""The responding runs side by side: EIRENE alone (fort.44 kept every 2 minutes) against the coupled runs (plasma_loop.sh), D2 only, whole torus.
responding_compare.py <folder with kept fort.44.*> <how many of the last to average> <loop folder> ... (last 3 blocks averaged; env BLOCKS)
entering = D2 made at the walls below + D2 coming down through the gates (also what went up before); share = pumped D2 / entering. +-: scatter of the mean."""
import glob, json, os, sys
import numpy as np
from gate_flow import tallies
walls = np.array([*range(39, 74), *range(75, 82), *range(89, 103), 103]) - 1; gates = np.array([103, 104])
def show(name, x):
    x = np.array(x); m, d = x.mean(0), x.std(0, ddof=1) / len(x) ** .5
    print("%-12s made below %.3g  down %.3g %.3g  up %.3g %.3g | entering %.3g +- %.1g, pumped %.3g +- %.1g, share %.4f +- %.4f" % (name[-12:], *m[:5], m[5], d[5], m[6], d[6], m[7], d[7]))
rows, gap = [], []
for f in sorted(glob.glob(sys.argv[1] + "/fort.44.*"))[-int(sys.argv[2]):]:
    t = tallies(f)
    if "wldrm(0)" not in t: continue
    down, up, hit = t["wldnm(0)"][gates], -t["wldrm(0)"][gates], t["wldnm(0)"][walls]; pump = .05 * hit[-1]
    made = (t["wldrm(0)"][walls] - hit).sum() + pump; gap.append((made + down.sum() - pump - up.sum()) / up.sum())        # leaves a wall, less what hit it (the pump keeps 5 %)
    rows.append([made, *down, *up, made + down.sum(), pump, pump / (made + down.sum())])
print("EIRENE: entering - pumped - up = %.2f %% of up" % (100 * np.mean(gap)))
show(sys.argv[1].rstrip("/"), rows)
for l in sys.argv[3:]:
    rows = []
    for c in sorted(glob.glob(l + "/trace*/model.json"), key=lambda c: int(c.split("trace")[-1].split("/")[0]))[-int(os.environ.get("BLOCKS", 3)):]:
        m, d = json.load(open(c)), json.load(open(c.replace("model", "exchange"))); tot = sum(d["made"]) + sum(d["down"]); rows.append([sum(d["made"]), *d["down"], *(np.array(m["returned"]) + d["own"]), tot, m["pumped"], m["share"]])
    show(l.rstrip("/"), rows)
