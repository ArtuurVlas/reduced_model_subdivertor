"""EIRENE alone with BGK collisions and open gates (case "open_coll", one fort.44 per iteration from coupling_snapshots.sh).
D2 numbers are also given per D2 set free or coming down below the gates: that takes out the noise in how many D atoms get there.
Usage: coupling_collisions_reference.py <case> [first iteration used]   (EIRENE reader modules)"""
import glob, json, os, sys
import numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__))); case = sys.argv[1]; first = int(sys.argv[2]) if len(sys.argv) > 2 else 10; sys.argv = sys.argv[:1]
exec(open("noise.py").read().split('K=["30"')[0])
w = np.array([*range(39, 74), *range(75, 82), *range(89, 103)]) - 1; pump = np.arange(57, 65); G = [103, 104]
def numbers(f):
    e = {k.replace(" ", ""): np.asarray(v) for k, v in (lambda e: e if isinstance(e, dict) else vars(e))(read_eirene_data_fields(f)).items()}
    t = lambda q: sum(e[f"{q}({s})"][:105].astype(float) for s in range(1, 10))
    nm, rm, na, ra = t("wldnm"), t("wldrm"), t("wldna"), t("wldra"); made = (na[w].sum() - ra[w].sum() - .05 * na[pump].sum()) / 2; down = -rm[G]; src = made + down.sum()
    return [.3 * nm[pump].sum(), *nm[G], *down, made, *(-ra[G]), .3 * nm[pump].sum() / src, *(nm[G] / src)]
x = np.array([numbers(f) for f in sorted(glob.glob(case + "/snap/fort.44.*")) or [case + "/b2mn.exe.dir/fort.44"]]); y = x[first:] if len(x) > first + 2 else x; n = len(y)
z = y - y.mean(0); rho = (z[1:] * z[:-1]).sum(0) / np.maximum((z**2).sum(0), 1e-300) if n > 3 else 0 * z[0]
err = y.std(0, ddof=1) / n**.5 * np.sqrt((1 + np.clip(rho, 0, .9)) / (1 - np.clip(rho, 0, .9))) if n > 1 else np.nan * y[0]
for name, m, s, a, b in zip(("D2 pumped", "D2 up, gate 1", "D2 up, gate 2", "D2 down, gate 1", "D2 down, gate 2", "D2 made by D below", "D down, gate 1", "D down, gate 2", "pumped / D2 source", "up gate 1 / D2 source", "up gate 2 / D2 source"), y.mean(0), err, x[0], y[-1]):
    print("%-22s %.5g +- %.2g (%.2f %%)   first iteration %.5g, last %.5g" % (name, m, s, 100 * s / m, a, b))
print(len(x), "iterations, used", n)
