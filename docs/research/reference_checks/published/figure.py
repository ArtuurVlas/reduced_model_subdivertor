"""Convergence of every case: distance of one characteristic number from its limit for zero cell size, against the size of the cells. Saves docs/research/2026-12-26-published-references-convergence.png"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from common import HERE, limit
from into_vacuum import exact
from summary import series

COLOR = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#191919", "#6a4ce2"]
std = lambda r: r["omega"] != 1.0 and r["factor"] == 1.0
one = lambda s: next(iter(s.values()), [])
LINES = [
    ("creep channel, flow", one(series("creep_channel", ("case", "Kn", "model"), lambda r: r["flow"], lambda r: std(r) and r["D"] == 96 and r["S"] < 16 and (r["case"], r["Kn"], r["model"]) == ("D5", "10.0", "ES-BGK")))),
    ("cavity, delta 1, return flow", one(series("cavity", ("case", "model"), lambda r: r["vortex"], lambda r: "vortex" in r and r["S"] == 8 and std(r) and r["D"] == 48 and (r["case"], r["model"]) == ("d1", "ES-BGK")))),
    ("cavity, delta 10, return flow", one(series("cavity", ("case", "model"), lambda r: r["vortex"], lambda r: "vortex" in r and r["S"] == 8 and std(r) and r["D"] == 48 and (r["case"], r["model"]) == ("d10", "ES-BGK")))),
    ("step, flow", one(series("step", ("model",), lambda r: r["flow"], lambda r: std(r) and r["D"] == 24 and r["S"] < 12 and r["model"] == "ES-BGK"))),
    ("box-channel-box, peak speed", one(series("box_channel_box", ("model",), lambda r: r["speed_peak"], lambda r: std(r) and r["D"] == 48 and r["S"] is None and r["model"] == "ES-BGK"))),
    ("slit into vacuum, flow", one(series("into_vacuum", ("l", "delta", "model"), lambda r: r["W"], lambda r: std(r) and (r["l"], r["delta"], r["model"], r["L"], r["D"], r["S"]) == (0, 1, "BGK", 30, 48, 8) and "W_void" in r))),
    ("channel without collisions, against the exact value", one(series("into_vacuum", ("l", "delta"), lambda r: r["W"], lambda r: std(r) and (r["l"], r["delta"], r["L"], r["D"]) == (10, 0, 10, 96)))),
    ("long channel, delta 1, flow", one(series("long_channel", ("delta", "model"), lambda r: r["G"], lambda r: (r["delta"], r["model"], r["L"], r["D"]) == (1, "BGK", 20, 48)))),
]
if __name__ == "__main__":
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 9, "text.color": "#191919", "axes.labelcolor": "#666666", "xtick.color": "#666666", "ytick.color": "#666666"})
    fig, ax = plt.subplots(figsize=(9.6, 4.4), dpi=160)
    ends = []
    for (name, s), color in zip(LINES, COLOR):
        if len(s) < 3:
            print("too few meshes:", name)
            continue
        h, v = np.array(s).T
        v0, p, u = limit(h, v)
        if "exact" in name:
            v0 = exact(10.0)
        elif np.isnan(p) or "cavity" in name:                                    # no steady approach: distance from the finest mesh, which then has no point of its own
            v0, h, v = v[-1], h[:-1], v[:-1]
        e = np.maximum(100 * np.abs(v / v0 - 1), 3e-3)
        ax.loglog(h, e, "-o", color=color, lw=2, ms=6, mec="white", mew=1)
        ends.append([h[-1], e[-1], name, p])
        print(f"{name}: limit {v0:.6g}, order {p:.1f}, finest mesh {e[-1]:.3f} %")
    for (h, e, name, p), side in zip(ends, ax.lines):
        side.set_label(name)
    ax.legend(loc="center left", bbox_to_anchor=(1.01, .5), frameon=False, labelcolor="#191919")
    a = np.array([.05, .2])
    ax.loglog(a, 6 * (a / .2)**2, "--", color="#999999", lw=1)
    ax.annotate("second order", (.1, 1.5), (4, -10), textcoords="offset points", color="#666666", fontsize=8)
    ax.set_xlim(.018, .6)
    ax.set_xticks([.02, .05, .1, .25, .5], ["1/50", "1/20", "1/10", "1/4", "1/2"])
    ax.minorticks_off()
    ax.set_xlabel("average cell size / height of the opening or side of the cavity")
    ax.set_ylabel("distance from the limit [%]")
    ax.set_title("Error of our own mesh, per case", loc="left", fontsize=11)
    ax.grid(True, which="major", color="#eeeeee", lw=.8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(HERE.parents[1] / "2026-12-26-published-references-convergence.png")
