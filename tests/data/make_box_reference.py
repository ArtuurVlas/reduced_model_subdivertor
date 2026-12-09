"""Write tests/data/box_reference.npz: box results of the code before the polygon geometry.

Run once, at commit 3e454b7 (before Task 2 of docs/plans/2026-12-09-arbitrary-geometry.md
changed the mesher):  python tests/data/make_box_reference.py
tests/test_box_regression.py checks that the box still gives these numbers.
"""
from pathlib import Path

import numpy as np

from montecarlo.tpmc import run_tpmc
from radiosity.moments import cell_average, moments_on_mesh
from radiosity.solver import run_model

GATES = {"gate1": [{"n": 1e19, "T": 500.0, "V": np.array([600.0, -600.0, 300.0])}],
         "gate2": [{"n": 3e19, "T": 300.0, "V": np.zeros(3)}]}


def main():
    r = run_model(0.05, 0.3, GATES)
    m = moments_on_mesh(r)
    c = cell_average(r, 4, 4)
    mc = run_tpmc(r["panels"], 0.3, GATES, n_particles=2000, seed=7, grid=(4, 4))
    p = r["panels"]
    np.savez(Path(__file__).with_name("box_reference.npz"),
             p0=p["p0"], p1=p["p1"], label=p["label"], segment=p["segment"],
             F=r["F"], Y=r["Y"], J=r["J"], Phi=r["Phi"], emitted=r["emitted"],
             arriving=r["arriving"], pumped_fraction=r["pumped_fraction"],
             leaving_gate1=r["leaving_fraction"]["gate1"], leaving_gate2=r["leaving_fraction"]["gate2"],
             nodes=m["nodes"], m_n=m["n"], m_nu=m["nu"], m_M=m["M"],
             c_n=c["n"], c_u=c["u"], c_T=c["T"], c_p=c["p"],
             mc_pumped_fraction=mc["pumped_fraction"], mc_arriving=mc["arriving"],
             mc_n=mc["cells"]["n"], mc_u=mc["cells"]["u"], mc_T=mc["cells"]["T"], mc_p=mc["cells"]["p"])


if __name__ == "__main__":
    main()
