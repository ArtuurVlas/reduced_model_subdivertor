"""Tables of all comparisons from results/*.jsonl: value on every mesh, limit for zero cell size with its uncertainty, difference from the published value. Run from the root: python3 docs/research/reference_checks/published/summary.py [name]"""
import json
import sys
from collections import defaultdict

import numpy as np

from common import HERE, limit


def load(name, *key):
    """Runs of a file by key; the last of equal runs counts."""
    out = {}
    f = HERE / "results" / f"{name}.jsonl"
    for line in (f.read_text().splitlines() if f.exists() else []):
        r = json.loads(line)
        out[tuple(str(r.get(k)) for k in key)] = r
    return out


def series(name, group, value, pick=lambda r: True, step=lambda r: 1 / r["m"]):
    """{group: [(cell size, value)]}, coarsest first."""
    out = defaultdict(dict)
    for r in load(name, *group, "m", "D", "S", "L", "omega", "factor").values():
        if pick(r) and "failed" not in r:
            out[tuple(r.get(k) for k in group)][step(r)] = value(r)
    return {k: sorted(v.items(), reverse=True) for k, v in out.items()}


def show(title, table, published=None, fmt="%.5f"):
    print("\n" + title)
    for k, v in table.items():
        h, y = np.array(v).T
        line = "  " + " ".join(str(x) for x in k).ljust(26) + " ".join(fmt % a for a in y)
        if len(y) >= 3:
            v0, p, u = limit(h, y)
            line += "  | limit " + fmt % v0 + " +- %.2f %%, order %.1f" % (100 * abs(u / v0), p)
        else:
            v0 = y[-1]
        for w, ref in (published(k) if published else {}).items():
            line += "  | %s %s: %+.2f %%" % (w, fmt % ref, 100 * (v0 / ref - 1))
        print(line)


def main(which):
    import tomllib
    ref = tomllib.loads((HERE / "references.toml").read_text())
    std = lambda r: r["omega"] != 1.0 and r["factor"] == 1.0
    eirene = lambda r: r["omega"] == 1.0 and r["factor"] > 1
    G = ("case", "Kn", "model")
    if which in ("all", "creep_channel"):
        hs = {(c, str(float(k))): (a, b) for c, k, a, b in ref["creep_channel"]["hard_spheres"]}
        sh = {(c, str(float(k))): (a, b) for c, k, a, b in ref["creep_channel"]["shakhov"]}

        def pub(k):
            o = {}
            if k[:2] in hs:
                o.update(zip(("DSMC", "Boltzmann"), hs[k[:2]]))
            if k[2] == "Shakhov" and k[:2] in sh:
                o.update(zip(("Shakhov particles", "Shakhov DVM"), sh[k[:2]]))
            return o
        show("creep channel, flow, D 96, m 4 8 16 (32)", series("creep_channel", G, lambda r: r["flow"], lambda r: std(r) and r["D"] == 96 and r["S"] < 16), pub)
        show("  with EIRENE's collisions (BGK, constant rate, 1.37 x)", series("creep_channel", G, lambda r: r["flow"], lambda r: eirene(r) and r["D"] == 96), pub)
        for q in ("n", "ux", "uy", "T"):
            for part in ("dsmc channel", "boltzmann channel", "boltzmann reservoirs"):
                print(f"  D5 Kn 10 {q:3s} {part}: rms/max % by m", {m: {round(1 / h): v for h, v in s} for (_, _, m), s in series("creep_channel", G, lambda r: r["rms_and_max_percent"][part][q], lambda r: std(r) and r["D"] == 96 and r["Kn"] == "10.0" and r["case"] == "D5").items()})
        for k in ("D", "S"):
            print(f"  D5 Kn 10 ES-BGK m 8 against {k}:", sorted((r[k], r["flow"]) for r in load("creep_channel", *G, "m", "D", "S", "omega", "factor").values() if r["case"] == "D5" and r["Kn"] == "10.0" and r["model"] == "ES-BGK" and r["m"] == 8 and (k == "D" and r["S"] == 8 or k == "S" and r["D"] == 48)))
    if which in ("all", "cavity"):
        G = ("case", "model")
        D = lambda r: r["D"] == 48
        show("cavity, smallest u_x on x = 1/2 over the lid speed, D 48, m 12 24 48", series("cavity", G, lambda r: r["ux_min"], lambda r: std(r) and D(r)), lambda k: {"Boltzmann": next(r["ux_min_reference"] for r in load("cavity", "case").values() if r["case"] == k[0])}, "%.6f")
        near = lambda k: {"Boltzmann": next(r["vortex_reference"] for r in load("cavity", "case").values() if r["case"] == k[0])}
        show("cavity, mean of the return flow on x = 1/2 over the lid speed, D 48, m 12 24 48 (96)", series("cavity", G, lambda r: r["vortex"], lambda r: std(r) and D(r) and "vortex" in r and r["S"] == 8), near, "%.6f")
        show("  with EIRENE's collisions", series("cavity", G, lambda r: r["vortex"], lambda r: eirene(r) and "vortex" in r), near, "%.6f")
        show("  smallest u_x with EIRENE's collisions", series("cavity", G, lambda r: r["ux_min"], lambda r: eirene(r)), lambda k: {"Boltzmann": next(r["ux_min_reference"] for r in load("cavity", "case").values() if r["case"] == k[0])}, "%.6f")
        for who, nm in (("rms_and_max_percent", "Boltzmann"), ("against_bgk", "their BGK")):
            for name_, pick in (("", std), (" EIRENE", eirene)):
                for k, s in series("cavity", G, lambda r: r.get(who, {}).get("blocks"), lambda r: pick(r) and D(r) and who in r).items():
                    print(f"  fields{name_} against {nm}", *k, "| rms/max % by m:", {round(1 / h): v for h, v in s})
        for k in ("D", "S"):
            for c in ("d01", "d1", "d10", "f2"):
                print(f"  {c} ES-BGK m 24 against {k}:", sorted((r[k], r["ux_min"]) for r in load("cavity", *G, "m", "D", "S", "omega", "factor").values() if r["case"] == c and r["model"] == "ES-BGK" and r["m"] == 24 and (k == "D" and r["S"] == (12 if c == "f2" else 8) or k == "S" and r["D"] == 48)))
    if which in ("all", "step"):
        show("step, flow, D 24, m 10 20 40", series("step", ("model",), lambda r: r["flow"], lambda r: std(r) and r["D"] == 24 and r["S"] < 12), lambda k: ref["step"]["flow"], "%.5f")
        show("  with EIRENE's collisions", series("step", ("model",), lambda r: r["flow"], eirene), lambda k: ref["step"]["flow"], "%.5f")
        for r in load("step", "model", "m", "D", "S", "factor").values():
            print("  ", {k: r[k] for k in ("model", "m", "D", "S", "factor", "flow")}, {w: {q: v for q, v in d.items()} for w, d in r["against"].items()})
    if which in ("all", "box_channel_box"):
        show("box-channel-box, largest speed on the centre line [m/s], D 48", series("box_channel_box", ("model",), lambda r: r["speed_peak"], lambda r: std(r) and (r["D"] == 48 and r["S"] is None or r["model"] == "none")), lambda k: {"Boltzmann": 10.7}, "%.3f")
        for r in load("box_channel_box", "model", "m", "D", "S", "factor").values():
            print("  ", {k: r.get(k) for k in ("model", "m", "D", "S", "factor", "speed_peak", "T_mid", "n_mid", "failed")}, r.get("rms_max_mean_percent"))
    if which in ("all", "long_channel"):
        for r in sorted(load("long_channel", "delta", "model", "m", "L", "D").values(), key=lambda r: (r["delta"], r["model"])):
            print("  delta %-4g %-7s m %d L %d D %d: G %.4f | Boltzmann hard spheres %+.2f %%, Maxwell %+.2f %%" % (r["delta"], r["model"], r["m"], r["L"], r["D"], r["G"], 100 * (r["G"] / r["boltzmann_hard_spheres"] - 1), 100 * (r["G"] / r["boltzmann_maxwell"] - 1))
                  + ("" if r["model"] != "BGK" or not r["bgk_published"] else " | published BGK %+.2f %%" % (100 * (r["G"] / r["bgk_published"] - 1))))
    if which in ("all", "into_vacuum"):
        for r in sorted(load("into_vacuum", "l", "delta", "model", "m", "L", "D", "S", "factor").values(), key=lambda r: (r["l"], r["delta"], r["factor"], r["model"], r["L"], r["D"], r["m"])):
            print("  l/h %-4g delta %-4g %-8s m %-2d L %-3g D %-3d S %s x%.2f:" % tuple(r[k] for k in ("l", "delta", "model", "m", "L", "D", "S", "factor")), "W %.5f, published %.4f (%+.2f %%), T_min %.0f, sweeps %d" % (r["W"], r["published"], 100 * (r["W"] / r["published"] - 1), r["T_min"], r["sweeps"]) if r.get("W") else r.get("failed"))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "all")
