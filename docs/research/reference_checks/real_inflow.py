"""Inflow molecule by molecule in the standard model (collisions/groups.py, divide): molecules drawn from Maxwellians against the Maxwellians themselves, and other rules for who goes to which group.
  rules      most likely   one Maxwellian per group, maximum likelihood (groups.divide)      given    chance from the Maxwellians given in gates (known here, not in general)
             energy        whole molecule in the group of E / 2 k                            beam     whole molecule in the group of m v^2 / 3 k (a beam of one speed)
Usage: real_inflow.py mix <box|jt60sa> <Kn> <seeds>       real_inflow.py cold       real_inflow.py ratio <Kn>     (env.sh)"""
import sys, time, warnings
from pathlib import Path
import numpy as np
W = Path(__file__).resolve().parents[3]; sys.path.insert(0, str(W))
from collisions import dvm, groups
from collisions.gas import rate_d2
from radiosity.constants import K_B, M_D2
from radiosity.geometry import box_geometry, load_geometry
from radiosity.mesh import build_mesh
MIX = {"gate1": [(1., 300., (0, 0, 0)), (.05, 6000., (0, 0, 0))], "gate2": [(.5, 300., (0, 0, 0)), (.05, 2000., (0, 0, 0))]}


def ends(panels, g):
    """(p0, p1, normal into the gas) of a straight gate"""
    k = panels["label"] == g; p = np.concatenate([panels["p0"][k], panels["p1"][k]]); d = (panels["p1"] - panels["p0"])[k][0]; d /= np.hypot(*d); t = p @ d
    return p[t.argmin()], p[t.argmax()], np.array([-d[1], d[0]])


def draw(gas, a, b, n, N, rng):
    """N molecules of every Maxwellian (n, T, V) in gas that cross from a to b in the direction n: the argument arriving"""
    out = []; L = np.hypot(*(b - a))
    for m in gas:
        s, V = np.sqrt(K_B * m["T"] / M_D2), np.asarray(m.get("V", (0, 0, 0)), float); u = V[:2] @ n / s
        big = rng.normal(size=(max(20 * N, 200000), 3)) * s + V; vn = big[:, :2] @ n; big, vn = big[vn > 0], vn[vn > 0]
        while (keep := rng.random(len(vn)) * (6 * s + max(u, 0) * s) < vn).sum() < N:
            more = rng.normal(size=(20 * N, 3)) * s + V; x = more[:, :2] @ n; big, vn = np.concatenate([big, more[x > 0]]), np.concatenate([vn, x[x > 0]])
        from math import erf, exp, pi
        flux = m["n"] * s * (exp(-u * u / 2) / (2 * pi)**.5 + u / 2 * (1 + erf(u / 2**.5)))
        out.append((a + rng.random(N)[:, None] * (b - a), big[keep][:N], np.full(N, flux * L / N)))
    return dict(zip(("place", "velocity", "strength"), (np.concatenate(x) for x in zip(*out))))


def single(E, limits, T0, factor):
    k = np.searchsorted(limits, E * factor / T0); c = np.eye(len(limits) + 1)[k]; return c


def rule(name, gas):
    """divide for a rule; gas: gate by gate, in the order in which solve asks"""
    real, todo = groups.divide, []
    def divide(E, w, limits, T0):
        if name == "most likely": return real(E, w, limits, T0)
        if name == "given":
            if not todo: todo.extend(gas.values())
            m = todo.pop(0); T = np.array([x["T"] for x in m]); p = np.array([x["n"] * x["T"]**.5 for x in m]); y = np.log(p) - 2 * np.log(T) - E[:, None] / T; y = np.exp(y - y.max(1, keepdims=True)); y /= y.sum(1, keepdims=True)
            c = np.zeros((len(E), len(limits) + 1)); np.add.at(c.T, np.searchsorted(limits, T / T0, side="right"), y.T)
        else: c = single(E, limits, T0, {"energy": 1 / 2, "beam": 2 / 3}[name])
        s = w @ c / w.sum(); return c, s, np.where(s > 0, (w * E) @ c / np.maximum(2 * s * w.sum(), 1e-300), T0)
    return divide


def case(name, Kn):
    geo, size = (box_geometry(), .04) if name == "box" else (load_geometry(W / "geometries/jt60sa_subdivertor.toml"), .03); panels, nodes, tri, _ = build_mesh(geo, size); mesh = dvm.Mesh(nodes, tri, panels, 24)
    L = 4 * mesh.area.sum() / panels["length"].sum(); n = np.sqrt(2 * K_B * 300 / M_D2) / rate_d2(300.) / L / Kn       # free path of the gas at gate 1 over the size of the room
    return geo, size, mesh, {g: [{"n": n * f, "T": T, "V": np.array(V, float)} for f, T, V in v] for g, v in MIX.items()}


def numbers(s): return np.array([*s["fractions"].values(), np.average(s["n"], weights=s["mesh"].area), np.average(s["T"], weights=s["mesh"].area * s["n"]), *((r["flux"] * r["energy"]).sum() for r in s["gates"].values())])


if __name__ == "__main__":
    what, *arg = sys.argv[1:]; np.set_printoptions(linewidth=200, suppress=True, precision=3)
    if what == "mix":
        geo, size, mesh, gas = case(arg[0], float(arg[1])); kw = dict(mesh=mesh, D=24, tol=1e-5); t = time.time(); one = groups.solve(geo, size, gas, **kw); ref = numbers(one); real = groups.divide
        print("%s Kn %s: pumped, gate 1, gate 2 %s, %.1f s; differences in %% of: pumped, up gate 1, up gate 2, mean n, mean T, energy up gate 1, gate 2" % (*arg[:2], ref[:3].round(4), time.time() - t), flush=True)
        q = numbers(groups.solve(geo, size, gas, ratio=2**.5, **kw)); print("  Maxwellians, ratio 1.41    ", 100 * (q / ref - 1), flush=True)
        wide = dvm.solve(geo, size, gas, rate=rate_d2, prandtl=2 / 3, es=True, accelerate=True, mesh=mesh, tol=1e-5); print("  Maxwellians, no groups     ", 100 * (numbers(wide) / ref - 1), flush=True)
        for name in ("most likely", "given", "energy", "beam"):
            out, t = [], time.time()
            for seed in range(int(arg[2])):
                rng = np.random.default_rng(seed); arr = {g: draw(v, *ends(mesh.panels, g), 50000, rng) for g, v in gas.items()}
                groups.divide = rule(name, gas); s = groups.solve(geo, size, gas, arriving=arr, **kw); groups.divide = real; out.append(numbers(s))
            d = 100 * (np.array(out) / ref - 1); print("  %-12s mean" % name, d.mean(0), " +- (one sample)", d.std(0, ddof=1), " %.1f s each, shares" % ((time.time() - t) / len(d)), *(x.round(3) for x in s["shares"].values()), "gap %.0e" % np.nanmax(abs(s["group_balance"])), flush=True)
