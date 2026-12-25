"""One-gas models against the particle simulation with hot walls, on the mesh of the simulation, collision rate from the cross section of the simulation (self_rate)."""
from cases import *
from collisions.gas import self_rate
from radiosity.mesh import build_mesh
case, f, h = sys.argv[1], sys.argv[2], float(sys.argv[3]); d = np.load(f); gas, kw = CASES[case]; gas = {g: v if isinstance(v, list) else [v] for g, v in gas.items()}
if "WCOLD" in os.environ: kw = {**kw, "T_wall": 300., "T_reflect": {g: 300. for g in half}}
geo = load_geometry(f"{W}/geometries/{J}.toml"); P, nodes, tri, _ = build_mesh(geo, h); mesh = dvm.Mesh(nodes, tri, P, 24); w = mesh.area; assert len(w) == len(d["n"])
hot = max(x["T"] for v in gas.values() for x in v) > 400
M = dict(none=dict(rate=0), BGK=dict(rate=self_rate), Shakhov=dict(rate=self_rate, prandtl=2/3), ES=dict(rate=self_rate, prandtl=2/3, es=True), ES_d2=dict(rate=dvm_rate if False else __import__("collisions.gas", fromlist=["x"]).rate_d2, prandtl=2/3, es=True))
if hot and "ONE" not in os.environ: M = dict(BGK=M["BGK"], ES=M["ES"], groups2=dict(ratio=2., rate=self_rate), groups141=dict(ratio=1.41, rate=self_rate))
for m, k in M.items():
    s = groups.solve(geo, h, gas, mesh=mesh, D=24, tol=1e-5, **k, **kw) if m.startswith("groups") else dvm.solve(geo, h, gas, mesh=mesh, D=24, S=28 if hot else 12, tol=1e-5, accelerate=k["rate"] != 0, **k, **kw)
    v = np.array([float(x) for x in s["fractions"].values()]); r = s["n"] / d["n"]
    print("%-12s %-8s" % (case + ("-cold" if "WCOLD" in os.environ else ""), m), v.round(5), "error % ", (100 * (v / d["f"] - 1)).round(2), "+-", (100 * d["e"] / d["f"]).round(2), "density mean %+.2f rms %.2f | T mean %+.2f rms %.2f %%" % (100 * (np.average(s["n"], weights=w) / np.average(d["n"], weights=w) - 1), 100 * np.sqrt(np.average((r - 1)**2, weights=w)), 100 * (np.average(s["T"], weights=w * s["n"]) / np.average(d["T"], weights=w * d["n"]) - 1), 100 * np.sqrt(np.average((s["T"] / d["T"] - 1)**2, weights=w))), flush=True)
