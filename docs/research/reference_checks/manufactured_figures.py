"""Figures of docs/research/2026-12-26-constructed-solutions.md. Arguments: folder with the results of the manufactured_*.py scripts, folder for the figures."""
import json, sys, warnings
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
W = Path(__file__).resolve().parents[3]; sys.path[:0] = [str(W), str(Path(__file__).parent)]
from collisions import manufactured as mm
from manufactured_study import MODELS, N0, T0, mesh
BLUE, ORANGE, AQUA, INK, SOFT = "#257de0", "#f47230", "#00b894", "#191919", "#666666"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "axes.labelcolor": INK,
                     "axes.titlesize": 10, "axes.titlelocation": "left", "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "lines.linewidth": 2, "lines.markersize": 6})
DATA, OUT = Path(sys.argv[1]), Path(sys.argv[2])
rows = lambda name: [json.loads(l) for l in open(DATA / name)] if (DATA / name).exists() else []


def convergence():
    fig, ax = plt.subplots(2, 4, figsize=(12, 6), layout="constrained")
    space = [r for r in rows("space.jsonl") if r["what"] == "space" and "error" in r]
    marks = {"BGK": ("o", BLUE), "Shakhov": ("s", ORANGE), "ES-BGK": ("^", AQUA)}
    for a, Kn in zip(ax[0], (10, 1, 0.1, 0.01)):
        for model, (mark, colour) in marks.items():
            r = [x for x in space if x["model"] == model and x["Kn"] == Kn]
            for field, style in (("n", "-"), ("T", ":")):
                a.loglog([x["h"] for x in r], [100 * x["error"][field][0] for x in r], style, marker=mark, color=colour, mfc="white" if field == "T" else colour, label=f"{model}, " + ("density" if field == "n" else "temperature"))
        h = np.array([0.012, 0.12])
        a.loglog(h, 100 * 0.9 * h**2, "--", color=SOFT, lw=1)
        a.text(0.035, 100 * 0.9 * 0.035**2 * 1.7, "slope 2", color=SOFT, ha="right")
        a.set(title=f"Mesh, Kn {Kn}", xlabel="size of a triangle / size of the room", ylim=(5e-4, 2))
    ax[0, 0].set_ylabel("rms error [%]"); ax[0, 0].legend(fontsize=7, frameon=False, loc="lower right")
    wall = [r for r in rows("rest2.jsonl") if r["what"] == "walls" and "error" in r]
    names = (("mean n", 0, "rms, triangle averages", BLUE, "o"), ("n", 0, "rms, inside triangles", ORANGE, "s"), ("n", 1, "largest, inside triangles", AQUA, "^"))
    r = [x for x in wall if x["Kn"] == 1 and x["D"] == 96]
    a = ax[1, 0]
    for field, i, label, colour, mark in names:
        a.loglog([x["h"] for x in r], [100 * x["error"][field][i] for x in r], marker=mark, color=colour, label=label)
    a.loglog(h, 100 * 1.0 * h**2 / 3, "--", color=SOFT, lw=1); a.loglog(h, 100 * 0.35 * h, "--", color=SOFT, lw=1)
    a.text(0.09, 100 / 3 * 0.09**2 * 0.55, "slope 2", color=SOFT); a.text(0.013, 100 * 0.35 * 0.013 * 1.4, "slope 1", color=SOFT)
    a.set(title="Mesh, three diffuse walls, Kn 1: density", xlabel="size of a triangle / size of the room", ylabel="error [%]"); a.legend(fontsize=7, frameon=False)
    a = ax[1, 1]
    r = [x for x in rows("rest.jsonl") if x["what"] == "angle" and x["model"] == "ES-BGK" and "error" in x]
    a.semilogy([2 * x["D"] for x in r], [100 * x["error"]["mean n"][0] for x in r], marker="o", color=BLUE, label="no walls (smooth in direction)")
    r = sorted([x for x in wall if x["Kn"] == 1 and x["level"] == 4], key=lambda x: x["D"])
    a.semilogy([2 * x["D"] for x in r], [100 * x["error"]["mean n"][0] for x in r], marker="s", color=ORANGE, label="three diffuse walls")
    a.set(title="Directions, Kn 1", xlabel="directions over the full turn", xscale="log"); a.set_xticks([4, 10, 24, 48, 96, 192], ["4", "10", "24", "48", "96", "192"]); a.minorticks_off(); a.legend(fontsize=7, frameon=False)
    a = ax[1, 2]
    for model, (mark, colour) in marks.items():
        r = [x for x in rows("rest.jsonl") if x["what"] == "speed" and x["model"] == model and "error" in x]
        a.semilogy([x["S"] for x in r], [100 * x["error"]["mean T"][0] for x in r], marker=mark, color=colour, label=model)
    a.set(title="Speeds, Kn 1: temperature", xlabel="number of speeds"); a.legend(fontsize=7, frameon=False)
    a.annotate("only the error of\nthe mesh is left", (20, 1.0e-3), (13, 1e-2), color=SOFT, fontsize=8, arrowprops=dict(arrowstyle="-", color=SOFT, lw=0.8))
    a = ax[1, 3]
    g = [x for x in rows("groups_own.jsonl") if "error" in x]
    for (field, label, colour, mark) in (("n0", "cold gas, density", BLUE, "o"), ("n1", "hot gas, density", ORANGE, "s"), ("T1", "hot gas, temperature", AQUA, "^")):
        r = [x for x in g if x["Kn"] == 1]
        a.loglog([x["h"] for x in r], [100 * x["error"][field] for x in r], marker=mark, color=colour, label=label)
    a.loglog(h, 100 * 0.1 * h**2 / 3, "--", color=SOFT, lw=1); a.text(0.05, 100 / 30 * 0.05**2 * 0.5, "slope 2", color=SOFT)
    a.set(title="Mesh, two temperature groups, Kn 1", xlabel="size of a triangle / size of the room"); a.legend(fontsize=7, frameon=False)
    fig.savefig(OUT / "2026-12-26-constructed-convergence.png", dpi=150)


def fields(level=2, Kn=1):
    """JT-60SA sub-divertor, diffuse walls included? no: all boundaries imposed; ES-BGK"""
    m, f = mesh(level, 16, "jt60sa_subdivertor", 0.06), mm.two_streams(0.6)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = mm.solve(f, m, Kn, 0.6, accelerate=True, tol=1e-7, S=16, **MODELS["ES-BGK"])
    X = m.xy[m.tri]
    n, u, T, *_ = f.moments(*np.moveaxis(np.einsum("qi,kix->kqx", mm.POINTS, X), -1, 0))
    na = n @ mm.WEIGHTS; ua = np.einsum("kq,kqx,q->kx", n, u, mm.WEIGHTS) / na[:, None]
    Ta = (n * (T + 2 / 3 * (u**2).sum(-1))) @ mm.WEIGHTS / na - 2 / 3 * (ua**2).sum(1)
    v0 = np.sqrt(2 * mm.K_B * T0 / mm.M_D2)
    rows_ = (("density [1e19 m$^{-3}$]", na, s["n"] / N0), ("flow in x [m/s]", ua[:, 0] * v0, s["u"][:, 0]), ("flow in y [m/s]", ua[:, 1] * v0, s["u"][:, 1]), ("temperature [K]", Ta * T0, s["T"]))
    blue = LinearSegmentedColormap.from_list("blue", ["#eaf2fc", "#257de0", "#0b2f5e"]); split = LinearSegmentedColormap.from_list("split", [BLUE, "#f0f0f0", ORANGE])
    fig, ax = plt.subplots(3, 4, figsize=(12, 8.2), layout="constrained")
    for j, (name, a, b) in enumerate(rows_):
        lo, hi = min(a.min(), b.min()), max(a.max(), b.max())
        d = 100 * (b - a) / (np.abs(a).max())
        for i, (v, cm, lim) in enumerate(((a, blue, (lo, hi)), (b, blue, (lo, hi)), (d, split, (-np.abs(d).max(), np.abs(d).max())))):
            c = ax[i, j].tripcolor(m.xy[:, 0], m.xy[:, 1], m.tri, facecolors=v, cmap=cm, vmin=lim[0], vmax=lim[1], rasterized=True)
            ax[i, j].set_aspect("equal"); ax[i, j].axis("off"); cb = fig.colorbar(c, ax=ax[i, j], shrink=0.8); cb.outline.set_visible(False)
            ax[i, j].set_title(("chosen: ", "computed: ", "difference [% of largest]: ")[i] + (name if i < 2 else name.split(" [")[0]), fontsize=8.5)
    fig.savefig(OUT / "2026-12-26-constructed-fields.png", dpi=150)
    print(m.K, {k: v for k, v in mm.errors(s, f, N0, T0).items()})


if __name__ == "__main__":
    fields(); convergence()
