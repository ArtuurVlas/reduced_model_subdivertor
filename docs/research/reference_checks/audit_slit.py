"""Slit between a reservoir and vacuum: mass flow W relative to free molecular, against DSMC of hard spheres.
Published: W = 1.535 at delta = 20 (Sharipov & Kozak, J. Non-Equilib. Thermodyn. 34 (2009), "about 1.535" as quoted in arXiv 1808.03801; the size of its
outer domain is not given there; the runs of that paper itself used a height of 20 a).
delta = a p1 / (viscosity(T1) v1), v1 = sqrt(2 k T1 / m). Hard spheres: viscosity ~ sqrt(T), so rate ~ sqrt(T). Wall without thickness. The vacuum side gets VOID times the density of the reservoir.
Run from the root: python3 docs/research/reference_checks/audit_slit.py <delta> <prandtl> <L/a> <size at the lip/a> [D] [S]
"""
import os
import sys
import time
from fractions import Fraction

import gmsh
import numpy as np

sys.path.insert(0, ".")
from collisions import dvm
from collisions.moc import RATE_EIRENE
from radiosity.constants import K_B, M_D2
from radiosity.mesh import panels_from_segments

VOID = float(os.environ.get("VOID", 1e-3))


def slit_mesh(L, h, D):
    """Chamber [-L, 0] x [-L, L] and its mirror image, joined only through the slit |y| < 1/2 at x = 0 (slit width 1)."""
    corners = [(0, -.5), (0, .5), (0, L), (-L, L), (-L, -L), (0, -L)]
    names = ["slit", "wall", "out", "out", "out", "wall"]
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    geo = gmsh.model.geo
    pts = [geo.addPoint(x, y, 0, h if abs(y) < 1 else L / 8) for x, y in corners]
    lines = [geo.addLine(pts[i], pts[(i + 1) % 6]) for i in range(6)]
    geo.addPlaneSurface([geo.addCurveLoop(lines)])
    geo.synchronize()
    gmsh.model.mesh.generate(2)
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    index = {t: i for i, t in enumerate(tags)}
    left = xyz.reshape(-1, 3)[:, :2].copy()
    tri = np.array([index[t] for t in gmsh.model.mesh.getElementsByType(2)[1]]).reshape(-1, 3)
    edges = [(np.array([index[t] for t in gmsh.model.mesh.getElements(1, l)[2][0]]).reshape(-1, 2), n) for l, n in zip(lines, names)]
    gmsh.finalize()
    left[np.abs(left[:, 0]) < 1e-9, 0] = 0.0
    shared = (left[:, 0] == 0) & (np.abs(left[:, 1]) < .5 + 1e-9)
    twin = np.where(shared, np.arange(len(left)), len(left) + np.cumsum(~shared) - 1)
    right = left[~shared] * [-1, 1]
    right[right[:, 0] == 0, 0] = 1e-6            # the solver finds nodes by their place: keep the two sides of the wall apart
    nodes = np.vstack([left, right])
    p0, p1, label = [], [], []
    for e, n in edges:
        if n == "slit":
            continue
        p0 += [*nodes[e[:, 0]], *nodes[twin[e[:, 1]]]]
        p1 += [*nodes[e[:, 1]], *nodes[twin[e[:, 0]]]]
        label += [{"out": "gate1"}.get(n, n)] * len(e) + [{"out": "gate2"}.get(n, n)] * len(e)
    return dvm.Mesh(nodes, np.vstack([tri, twin[tri][:, ::-1]]), panels_from_segments(p0, p1, label), D)


def flow(delta, prandtl, L, h, D=48, S=12, T=300.0):
    v1 = np.sqrt(2 * K_B * T / M_D2)
    n = max(delta, 1e-3) * v1 / RATE_EIRENE
    mesh = slit_mesh(L, h, D)
    s = dvm.solve(None, None, {"gate1": {"n": n, "T": T}, "gate2": {"n": VOID * n, "T": T}}, rate=(lambda x: RATE_EIRENE * np.sqrt(x / T)) if delta else 0, zeta_pump=1.0,
                  D=D, S=S, mesh=mesh, accelerate=delta > 0, prandtl=prandtl, tol=1e-5, es="ES" in os.environ)
    P, unit = mesh.panels, n * v1 / (2 * np.sqrt(np.pi))
    back = VOID * P["length"][P["label"] == "gate2"].sum()
    return s["fractions"]["gate2"] * s["inflow"] / unit - back, s


if __name__ == "__main__":
    delta, pr, L, h = float(sys.argv[1]), float(Fraction(sys.argv[2])), float(sys.argv[3]), float(sys.argv[4])
    D, S = (int(x) for x in (sys.argv[5:7] or (48, 12)))
    t = time.time()
    W, s = flow(delta, pr, L, h, D, S)
    print(f"delta {delta:g} Pr {sys.argv[2]:>3} L {L:g} lip {h:g} D {D} S {S}: W = {W:.4f}   ({s['mesh'].K} cells, {s['sweeps']} sweeps, balance {s['balance']:.5f}, {time.time()-t:.0f} s)", flush=True)
