"""Figure of the lid-driven cavity against Navier-Stokes: profiles at Re 100, 400, 1000 and convergence with the mesh at Re 100.
Usage: figure_continuum.py <folder with profile_<Re>.npz of continuum_cavity.py> <out.png>. Numbers of the right panel: results/continuum_cavity.jsonl."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
T = json.loads((HERE / "continuum_cavity.json").read_text())
INK, SOFT, GRID = "#1f1f1f", "#5f5f5f", "#e3e3e3"
COLOR = {"100": "#257de0", "400": "#f47230", "1000": "#00b894"}
plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "axes.edgecolor": GRID, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": .7, "axes.axisbelow": True})
fig, ax = plt.subplots(1, 3, figsize=(13, 4.6), layout="constrained")
for Re, c in COLOR.items():
    f = np.load(Path(sys.argv[1]) / f"profile_{Re}.npz")
    ax[0].plot(f["u"], f["x"], color=c, lw=2, label=f"Re {Re}")
    ax[1].plot(f["x"], f["v"], color=c, lw=2, label=f"Re {Re}")
    ax[0].plot(T[Re]["u(1/2,y)"], T["x"], "o", ms=6, mfc="white", mec=c, mew=1.5)
    ax[1].plot(T["x"], T[Re]["v(x,1/2)"], "o", ms=6, mfc="white", mec=c, mew=1.5)
ax[0].plot([], [], "o", ms=6, mfc="white", mec=SOFT, mew=1.5, label="Marchi 2009")
ax[0].set(xlabel="horizontal velocity / lid speed", ylabel="height y / L")
ax[0].set_title("Vertical centre line", loc="left", fontsize=11, weight="bold")
ax[0].legend(frameon=False, loc="lower right")
ax[1].set(xlabel="position x / L", ylabel="vertical velocity / lid speed")
ax[1].set_title("Horizontal centre line", loc="left", fontsize=11, weight="bold")
R = {}
for line in (HERE / "results/continuum_cavity.jsonl").read_text().splitlines():
    r = json.loads(line)
    if r["Re"] == 100 and r["model"] == "BGK" and r["D"] == 24:
        R[r["m"], r["U"]] = np.array(r["u"] + r["v"])
exact, m = np.array(T["100"]["u(1/2,y)"] + T["100"]["v(x,1/2)"]), np.array([12, 24, 48, 96])
rms = lambda x: 100 * np.sqrt(((x - exact)**2).mean())
raw, free = [rms(R[i, .1]) for i in m], [rms(2 * R[i, .05] - R[i, .1]) for i in m]
print("mesh", m, "Kn 0.0018:", np.round(raw, 3), "slip taken out:", np.round(free, 3))
a = ax[2]
a.loglog(m, raw, "o-", color="#f47230", lw=2, ms=8)
a.loglog(m, free, "o-", color="#257de0", lw=2, ms=8)
a.loglog(m, free[1] * (24 / m)**2, "--", color=SOFT, lw=1)
a.text(97, raw[-1] * 1.15, "at Kn 0.0018:\nslip is left", ha="right", va="bottom", color=INK)
a.text(m[2] * .93, free[2] * .8, "slip extrapolated\nto zero", ha="right", va="top", color=INK)
a.text(13.2, free[1] * (24 / 13.2)**2 * 1.12, "second order", color=SOFT, rotation=-38, ha="left", va="bottom", fontsize=9)
a.set_xticks(m, [str(i) for i in m]); a.minorticks_off()
a.set_yticks([.01, .1, 1], ["0.01 %", "0.1 %", "1 %"]); a.set_ylim(.008, 2.5)
a.set(xlabel="cells per side", ylabel="rms error, % of the lid speed")
a.set_title("Convergence at Re 100", loc="left", fontsize=11, weight="bold")
fig.suptitle("Lid-driven cavity: our kinetic solver (lines) reaches the Navier-Stokes solution (circles)", x=.01, ha="left", fontsize=13, weight="bold")
fig.savefig(sys.argv[2], dpi=150, facecolor="white")
