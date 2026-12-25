import sys, json, time, os
from math import sqrt
import numpy as np
from pathlib import Path
W = str(Path(__file__).resolve().parents[4])
sys.dont_write_bytecode = True
sys.path.insert(0, W)
from collisions import dvm, groups
from radiosity.geometry import load_geometry
J = "jt60sa_subdivertor"
half = {"gate1": .5, "gate2": .5}
def mix(Kn, share=0, T=300.):
    n = 9e19 / Kn
    return {g: [{"n": n * (1 - share), "T": 300.}] + ([{"n": n * share * sqrt(300 / T), "T": T}] if share else []) for g in half}
def spread(Kn, temps):
    "The flux of 300 K gas at this Kn, shared equally by gases of all these temperatures."
    return {g: [{"n": 9e19 / Kn / len(temps) * sqrt(300 / T), "T": T} for T in temps] for g in half}
seg = ("inner_wall", "pump", "outer_wall", "dome")
CASES = {   # gas, extra keywords
 "cold_kn1": (mix(1), {}), "cold_kn0p1": (mix(.1), {}),
 "cold_kn30": (mix(30), {}), "step_kn1": (mix(1), {}), "step_kn30": (mix(30), {}), "step_hot12": (mix(1, .12, 20000.), {}),
 "hot12_kn1": (mix(1, .12, 20000.), {}),
 "allhot": ({"gate1": {"n": 3.6e19, "T": 1500., "V": (-500., -500., 0.)}, "gate2": {"n": 3.6e19, "T": 1000., "V": (300., -500., 0.)}}, dict(absorbance=half, T_reflect={g: 300. for g in half})),
 "walls_kn2p5": (mix(2.5), dict(absorbance=half, T_wall=812., T_reflect={g: 812. for g in half})),
 "walls_kn0p5": (mix(.5), dict(absorbance=half, T_wall=812., T_reflect={g: 812. for g in half})),
 "dome_kn0p5": (mix(.5), dict(absorbance=half, T_wall={s: 1200. if s == "dome" else 300. for s in seg}, T_reflect={g: 300. for g in half})),
 "dome_kn2p5": (mix(2.5), dict(absorbance=half, T_wall={s: 1200. if s == "dome" else 300. for s in seg}, T_reflect={g: 300. for g in half})),
 "dome2400_kn0p5": (mix(.5), dict(absorbance=half, T_wall={s: 2400. if s == "dome" else 300. for s in seg}, T_reflect={g: 300. for g in half})),
 "allhot_dome": ({"gate1": {"n": 3.6e19, "T": 1500., "V": (-500., -500., 0.)}, "gate2": {"n": 3.6e19, "T": 1000., "V": (300., -500., 0.)}}, dict(absorbance=half, T_wall={s: 1200. if s == "dome" else 300. for s in seg}, T_reflect={g: 300. for g in half})),
 "broad_kn1": (spread(1, (300., 1000., 3000., 10000.)), {}), "broad_kn0p3": (spread(.3, (300., 1000., 3000., 10000.)), {}),
 "walls_hot12": (mix(1, .12, 20000.), dict(absorbance=half, T_wall=812., T_reflect={g: 812. for g in half})),
}
def run(case, h=.015, D=24, S=None, S_hot=16, ratio=2., tol=1e-5, mesh=None, mod=groups, name=J, **more):
    gas, kw = CASES[case]
    if case.startswith("step"): name, h = "step", max(h, .02)
    geo = load_geometry(f"{W}/geometries/{name}.toml")
    if mesh is None:
        from radiosity.mesh import build_mesh
        P, nodes, tri, _ = build_mesh(geo, h); mesh = dvm.Mesh(nodes, tri, P, D)
    t = time.process_time()
    s = mod.solve(geo, h, gas, D=D, S=S, S_hot=S_hot, ratio=ratio, tol=tol, mesh=mesh, **kw, **more)
    return s, time.process_time() - t
