# Error of the reduced sub-divertor model against an isolated sub-divertor in Eirene: table of the fractions, maps of
# the error in the D2 gas, arriving flux along the boundary with its error. Positive: the reduced model is too high.
# The reduced model is solved again on every run. Load the modules first (rmodel, or source setup.csh). The Eirene
# output is read with the post-processing in solps-iter, which has to be next to this folder; SOLPS is not needed.

import os
import sys
base = os.path.dirname(os.path.abspath(__file__))
dir_solps = os.path.join(base, "../solps-iter/")
sys.path.append(dir_solps)
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.path import Path
from eirene_error import *
from radiosity.constants import K_B, M_D2
from radiosity.moments import moments
from radiosity.solver import run_model
from run import load_case
from scripts.PythonPostProcessing.IO import *
from scripts.PythonPostProcessing.Calc import *
from scripts.PythonPostProcessing.Plotting import *


### Case
dir_run = dir_solps + "runs/JT60SA_narrow_Donly/shielded_subdivertor/"
case_reduced = os.path.join(base, "results/2026-12-23_153508/case.toml")
outdir = os.path.dirname(case_reduced) + "/"            # figures next to the case
segments = {"inner_wall": ("wall", [*range(39, 58)]),   # Eirene surfaces, counter-clockwise
            "pump":       ("pump", [*range(58, 66)]),
            "outer_wall": ("wall", [*range(66, 74), *range(75, 82)]),
            "gate1":      ("gate", [104]),
            "dome":       ("wall", [*range(89, 103)]),
            "gate2":      ("gate", [105])}
strata = {"gate1": 8, "gate2": 9}                       # source on each gate


### Read Eirene
fort44 = read_eirene_data_fields(dir_run + "fort.44")
fort46 = read_eirene_data_fields(dir_run + "fort.46")
source = read_userfluxparm(dir_run + "b2.neutrals.parameters")                  # D atoms/s
tri_mesh = read_triangle_mesh_us(dir_run + "fort.33", dir_run + "fort.34", dir_run + "fort.35")
tria = TriangleGrid(tri_mesh.nodes, tri_mesh.cells, tri_mesh.plasma_cell)
inflow = {gate: source[k - 1] / 2.0 for gate, k in strata.items()}              # D2/(s m)
panels = subdivertor_fluxes(fort44, segments, strata)
fractions = subdivertor_fractions(panels, inflow)


### Solve the reduced model
case = load_case(case_reduced)
reduced = run_model(case["mesh_size"], case["zeta"], case["gates"], case["T_wall"], case["geometry"],
                    case["absorbance"], case["T_reflect"])
check_same_inflow(inflow, reduced["inflow"])


### Errors
inside = subdivertor_triangles(tria, Path(panels.p0))[1]                        # not those through a gate
corners = tria.nodes[tria.cells[inside]]
side1, side2 = corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
area = 0.5 * np.abs(side1[:, 0] * side2[:, 1] - side1[:, 1] * side2[:, 0])
d2 = neutrals(fort46, tria, "m", 4)
n, T = d2.n[inside], d2.t[inside] * 1.602176634e-19 / K_B
eirene = {"n": n, "p": n * K_B * T, "T": T, "speed": np.hypot(d2.vr, d2.vz)[inside]}
gas = average_over_triangles(lambda points: moments(points, reduced), corners, M_D2)
errors = {name: error_percent(gas[name], eirene[name]) for name in ("n", "p", "T")}
errors["speed"] = error_percent(gas["speed"], eirene["speed"], scale=eirene["speed"].max())
errors["Phi"] = error_percent(average_over_panels(reduced, panels), panels.Phi)

print("fraction      Eirene   reduced  difference")
print("%-10s%10.4f%10.4f%+12.4f" % ("pumped", fractions["pumped_fraction"], reduced["pumped_fraction"],
                                   reduced["pumped_fraction"] - fractions["pumped_fraction"]))
for gate, f in fractions["leaving_fraction"].items():
    print("%-10s%10.4f%10.4f%+12.4f" % ("out " + gate, f, reduced["leaving_fraction"][gate],
                                       reduced["leaving_fraction"][gate] - f))
print("\nerror [%]       mean       rms   largest")
for name, error in errors.items():
    print("%-10s%+10.3f%10.3f%+10.3f" % (name, *error_summary(error, panels.length if name == "Phi" else area)))


### Plot maps
fig, axs = plt.subplots(1, 4, figsize=(18, 5), layout="constrained")
for ax, name, title in zip(axs, ("n", "p", "T", "speed"), ("density  $n$", "pressure  $p$", "temperature  $T$",
                                                           "in-plane flow speed  $|u|$")):
    limit = np.percentile(np.abs(errors[name]), 98)
    colours = PolyCollection(corners, array=errors[name], cmap="RdBu_r", edgecolors="face", clim=(-limit, limit))
    ax.add_collection(colours)
    fig.colorbar(colours, ax=ax, shrink=0.8, extend="both",
                 label="error [% of the peak speed]" if name == "speed" else "error [%]")
    plot_panels(ax, panels)
    ax.set_title(title)
fig.suptitle("Error of the reduced model against Eirene")
fig.savefig(outdir + "error_maps.png", dpi=200, bbox_inches="tight")


### Plot fluxes
fig, (top, bottom) = plt.subplots(2, 1, figsize=(14, 7), sharex=True, height_ratios=[1.5, 1], layout="constrained")
distance = np.r_[0.0, np.cumsum(panels.length)]
top.stairs(panels.Phi, distance, baseline=None, color="#222222", lw=2.5, label="Eirene")
for name in segments:
    k, kr = np.flatnonzero(panels.segment == name), reduced["panels"]["segment"] == name
    start, end = distance[k[0]], distance[k[-1] + 1]
    s = np.r_[0.0, np.cumsum(reduced["panels"]["length"][kr])]
    top.stairs(reduced["Phi"][kr], start + s * (end - start) / s[-1], baseline=None, color="#257de0", lw=1.5,
               label="reduced model" if name == "inner_wall" else None)
    top.text((start + end) / 2, 1.02, name, transform=top.get_xaxis_transform(), ha="center")
    for ax in (top, bottom):
        ax.axvline(end, color="#bbbbbb", lw=0.8)
bottom.stairs(errors["Phi"], distance, baseline=None, color="#222222", lw=1.5)
bottom.axhline(0.0, color="#888888", lw=0.8)
top.set_ylabel(r"arriving flux  $\Phi$ [m$^{-2}$ s$^{-1}$]")
top.set_ylim(bottom=0)
top.legend(frameon=False, loc="lower left")
bottom.set_ylabel("error [%]")
bottom.set_xlabel("distance along the boundary, counter-clockwise [m]")
bottom.set_xlim(0, distance[-1])
fig.savefig(outdir + "error_fluxes.png", dpi=200, bbox_inches="tight")

show_figures(outdir + "error_maps.png", outdir + "error_fluxes.png")
