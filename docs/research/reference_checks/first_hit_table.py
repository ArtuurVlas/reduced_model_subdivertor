"""Free-molecular coupling at the first wall hit: a wall forgets where a molecule came from (diffuse re-emission), so
exit[o, i] = probability that a molecule which hits panel i ends at o (pump, gate 1, gate 2) is a fixed table: geometry, pump and gates only.
Checks: (1) table x first hits = view factor model, for cold and hot drifting inflow with ONE table; (2) first hits known only per straight wall piece."""
import sys, time
from pathlib import Path
import numpy as np
W = str(Path(__file__).resolve().parents[3]); sys.path.insert(0, W)
from radiosity.geometry import load_geometry
from radiosity.solver import run_model
geo = load_geometry(W + "/geometries/jt60sa_subdivertor.toml"); A = {"gate1": .5, "gate2": .5}; h = float(sys.argv[1]) if len(sys.argv) > 1 else .01
cold = {g: [{"n": 1e19, "T": 300., "V": np.zeros(3)}] for g in A}
hot = {"gate1": [{"n": 1e19, "T": 1500., "V": np.array([-500., -500., 0.])}], "gate2": [{"n": 1e19, "T": 1000., "V": np.array([300., -500., 0.])}]}
table = None
for name, g in (("cold", cold), ("hot, drifting", hot)):
    t = time.perf_counter(); m = run_model(h, .3, g, geometry=geo, absorbance=A); t1 = time.perf_counter() - t
    P, F, Y, z = m["panels"], m["F"], m["Y"], m["zeta"]; out = np.stack([P["label"] == o for o in ("pump", "gate1", "gate2")])
    if table is None:
        t = time.perf_counter(); table = (out * z) @ np.linalg.inv(np.eye(len(z)) - F.T * (1 - z)); t2 = time.perf_counter() - t
        print("%d panels, view factor model %.1f s, table from its matrix %.3f s, columns add up to 1 within %.0e" % (len(z), t1, t2, abs(table.sum(0) - 1).max()))
    full = np.array([m["pumped_fraction"], *(m["leaving_fraction"][x] for x in A)])
    # first hits per straight piece of wall, spread evenly over it
    d = P["p1"] - P["p0"]; ang = np.round(np.arctan2(d[:, 1], d[:, 0]), 5); piece = np.concatenate([[0], np.cumsum((np.diff(ang) != 0) | (P["label"][1:] != P["label"][:-1]))])
    L = P["length"]; Yc = (np.bincount(piece, Y) / np.bincount(piece, L))[piece] * L
    print("%-14s model" % name, full.round(5), "table x first hits", (table @ Y / Y.sum()).round(5), "| hits per straight piece (%d)" % (piece[-1] + 1), (table @ Yc / Yc.sum()).round(5))
