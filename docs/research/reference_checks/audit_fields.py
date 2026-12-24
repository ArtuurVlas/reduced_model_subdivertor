"""DG solver (and view factors) against EIRENE beyond the pumped fraction: density, flow, temperature per EIRENE triangle and flux per surface.
First audit_extract.py. Arguments: mesh size [m], cases (inf_300, 30, 10, 5, 2p5, 1, 0p5, hotwall, hotgas; "x" behind it: also with EIRENE's
cells and the cells cut by the gates copied in, as cells_nonlinear.py). EIRENE's fields are one iteration: the noise is estimated from the runs without collisions."""
import re, sys, time
from pathlib import Path
import numpy as np
W = str(Path(__file__).resolve().parents[3]); sys.path.insert(0, W)
from radiosity.geometry import load_geometry
from radiosity.mesh import build_mesh
from radiosity.solver import panel_zeta
from radiosity.gatesource import complete_absorbance
from collisions import dvm
E = np.load("/tmp/claude-2538070/audit/eirene_fields.npz"); tri, share = E["tri"], E["share"]; a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
cr = lambda u, v: u[..., 0] * v[..., 1] - u[..., 1] * v[..., 0]
A = {"gate1": .5, "gate2": .5}; N = len(tri); area = .5 * abs(cr(b - a, c - a)); LEAVE = {"30": 10, "10": 10, "5": 10, "2p5": 10, "1": 20, "0p5": 40, "hotwall": 10, "hotgas": 35}


class Cells(dvm.Mesh):          # from cells_nonlinear.py: rate, flow and temperature averaged over EIRENE's cells, and diluted in cells cut by the gates
    def __init__(self, *args):
        super().__init__(*args); self.cell = np.empty(self.K, int); self.on = False
        for i, p in enumerate(self.xy[self.tri].mean(1)):
            q = np.stack([cr(b - a, p - a), cr(c - b, p - b), cr(a - c, p - c)]); q = np.where(q.sum(0) > 0, q, -q); self.cell[i] = np.argmax(q.min(0) / q.sum(0))
        self.volume = np.bincount(self.cell, self.area, N); self.share = np.minimum(share, 1)[self.cell]

    def average(self, m):
        return np.stack([np.bincount(self.cell, self.area * x, N) / np.maximum(self.volume, 1e-30) for x in m.T], 1)

    def sweep(self, src, em, shape, sig, *args, **kw):
        if self.on:
            m = src.mean(1); M = self.average(m)[self.cell]; sig = sig * M[:, 0] / m[:, 0] * self.share; src = src[:, :, :1] * (M / M[:, :1])[:, None, :]
        return super().sweep(src, em, shape, sig, *args, **kw)


def points(m):                  # which solver triangle, for fine sampling of EIRENE's cells: 36 points per cell
    k = 8; l = np.array([(i + 1 / 3, j + 1 / 3) for i in range(k) for j in range(k - i)] + [(i + 2 / 3, j + 2 / 3) for i in range(k - 1) for j in range(k - 1 - i)]) / k
    l = np.c_[1 - l.sum(1), l]; q = np.einsum("qk,ckx->cqx", l, tri).reshape(-1, 2)
    import matplotlib.tri as mt
    return mt.Triangulation(*m.xy.T, m.tri).get_trifinder()(*q.T).reshape(N, -1), q.reshape(N, -1, 2)


size = float(sys.argv[1]); geo = load_geometry(W + "/geometries/jt60sa_subdivertor.toml"); P, nodes, triangles, _ = build_mesh(geo, size); mesh = Cells(nodes, triangles, P, 48)
finder, _q = points(mesh); good = (share > .998) & (finder >= 0).all(1); wg = area[good]
label = P["label"]; zeta = panel_zeta(P, .3, complete_absorbance(P, A, .3)); mid = (P["p0"] + P["p1"]) / 2; e0, e1 = E["p0"], E["p1"]; t = e1 - e0
s_ = np.clip(((mid[:, None] - e0) * t).sum(2) / (t**2).sum(1), 0, 1); surf = np.hypot(*np.moveaxis(mid[:, None] - e0 - s_[..., None] * t, 2, 0)).argmin(1)
rms = lambda x, w: np.average(np.asarray(x)**2, weights=w)**.5; prev = {}
for arg in sys.argv[2:]:
    case = arg.rstrip("x"); free = case.startswith("inf"); hot = case.startswith("hot"); kn = "2p5" if hot else case; n0 = 9e19 / float(kn.replace("p", ".")) if not free else 3e18
    name = "shielded_kn30_nocoll" if free else "shielded_kn2p5_coll_" + case if hot else "shielded_kn%s_coll" % kn; Tw = 812. if case == "hotwall" else 300.
    g = {k: {"n": n0, "T": 300.} for k in A} if case != "hotgas" else {"gate1": {"n": n0, "T": 1500., "V": (-500., -500., 0.)}, "gate2": {"n": n0, "T": 1000., "V": (300., -500., 0.)}}
    kw = dict(rate=0 if free else dvm.RATE_EIRENE, absorbance=A, D=48, S=16, mesh=mesh, accelerate=not free, T_wall=Tw, T_reflect={k: Tw for k in A}, tol=1e-5)
    mesh.on = False; t0 = time.time(); s = dvm.solve(geo, size, g, **kw); runs = [("solver", s)]
    if arg.endswith("x"):
        mesh.on = True; runs.append(("solver in EIRENE's cells", dvm.solve(geo, size, g, start=s, **kw)))
    ei = {k: E[k + "_" + name][good] for k in ("n", "T", "ur", "uz")}; phi = E["phi_" + name]; its = E["its_" + name]; fr = E["last_" + name] if free else its[LEAVE[case]:].mean(0)
    for lab, s in runs:
        n, u, T = s["n"], s["u"], s["T"]; m = lambda x: x[finder].mean(1)[good]; nn = m(n); uu = np.stack([m(n * u[:, i]) / nn for i in (0, 1)], 1); TT = m(n * (T + dvm.M_D2 / (3 * dvm.K_B) * (u**2).sum(1))) / nn - dvm.M_D2 / (3 * dvm.K_B) * (uu**2).sum(1)
        dn = 100 * (nn / ei["n"] - 1); du = np.hypot(uu[:, 0] - ei["ur"], uu[:, 1] - ei["uz"]); dT = TT - ei["T"]
        n00, v0 = n0, np.sqrt(2 * dvm.K_B * Tw / dvm.M_D2)
        nrm = np.stack([P["p1"][:, 1] - P["p0"][:, 1], P["p0"][:, 0] - P["p1"][:, 0]], 1)
        unit = mesh.w * np.clip(-(nrm @ np.stack([mesh.ex, mesh.ey])), 0, None).sum(1) * np.sqrt(np.pi) / 4; hits = s["x"][18 * mesh.K:] * unit / (1 - zeta) * n00 * v0
        F = np.bincount(surf, hits, len(e0)) / np.bincount(surf, P["length"], len(e0)); df = 100 * (F / phi - 1); w = E["length"]
        f = np.array([float(x) for x in s["fractions"].values()])
        print("%-8s %-24s pumped %.5f / EIRENE %.5f (%+.5f) | n mean %+.2f %% rms %.2f worst %+.1f | u rms %.1f of %.0f m/s | T mean %+.1f rms %.1f K of %.0f | flux/surface: mean %+.2f rms %.2f worst %+.1f %% | %.1f s, balance-1 %.0e"
              % (case, lab, f[0], fr[0], f[0] - fr[0], np.average(dn, weights=wg), rms(dn, wg), dn[abs(dn).argmax()], rms(du, wg), rms(np.hypot(ei["ur"], ei["uz"]), wg), np.average(dT, weights=wg), rms(dT, wg), np.average(ei["T"], weights=wg), np.average(df, weights=w), rms(df, w), df[abs(df).argmax()], time.time() - t0, s["balance"] - 1), flush=True)
        by = " ".join("%s %+.2f" % (g_, 100 * ((F * w)[E["segment"] == g_].sum() / (phi * w)[E["segment"] == g_].sum() - 1)) for g_ in ("inner_wall", "pump", "outer_wall", "gate1", "dome", "gate2")); print("         flux by wall [%%]: %s" % by)
# noise of one iteration, from the runs without collisions (more particles there, see notes) scaled by their inflow
q = ["shielded_kn%s_nocoll" % k for k in ("30", "10", "5", "2p5", "1", "0p5")]; X = np.array([E["n_" + k][good] / sum(E["inflow_" + k]) for k in q]); print("EIRENE scatter between the runs without collisions: n rms %.2f %%, flux rms %.2f %%" % (rms(X.std(0, ddof=1) / X.mean(0) * 100, wg), rms(np.std([E["phi_" + k] / sum(E["inflow_" + k]) for k in q], 0, ddof=1) / np.mean([E["phi_" + k] / sum(E["inflow_" + k]) for k in q], 0) * 100, E["length"])))
