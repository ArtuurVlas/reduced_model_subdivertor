"""Fluid model with slip, isothermal at 300 K: the dense-gas half of the simple baseline.

Steady compressible Navier-Stokes, p = n k T, BGK viscosity mu = k T / rate, no temperature equation. Taylor-Hood elements
(velocity quadratic, density linear) on the triangles of the other solvers, Picard iteration.
Walls: no flow through, slip u_t = 1.016 (mu v0 / p) du_t/dn (BGK, Sharipov & Seleznev 1998, eq. 3.77).
Gates and pump, capture zeta: outflow J = v0 (n - n_res) / eps, eps = 2.132 + 2 sqrt(pi) (1 - zeta) / zeta (Kalempa & Graur 2024,
arXiv 2406.00760, Table 2, fit in docs/research/round1/two-simple-models.md); n_res = n_in / zeta. Derived for small net flux.
Scaled inside: density n0, speed v0 = sqrt(2 k T / m), length m, pressure n / 2, viscosity v0 / (2 rate n0).
"""
import time

import numpy as np
from scipy.sparse import coo_matrix, bmat, diags
from scipy.sparse.linalg import splu

from collisions.moc import RATE_EIRENE
from radiosity.constants import K_B, M_D2
from radiosity.gatesource import complete_absorbance
from radiosity.geometry import refuse_plates
from radiosity.mesh import build_mesh
from radiosity.solver import panel_zeta

SLIP = 1.016
CORNER = 0.3         # sine of the angle between two panels above which a node gets both normals, below it their mean
jump = lambda zeta: 2.132 + 2 * np.sqrt(np.pi) * (1 - zeta) / zeta
# six-point rule on a triangle, degree 4
_a, _b = 0.445948490915965, 0.091576213509771
_BARY = np.array([[1 - 2 * _a, _a, _a], [_a, 1 - 2 * _a, _a], [_a, _a, 1 - 2 * _a], [1 - 2 * _b, _b, _b], [_b, 1 - 2 * _b, _b], [_b, _b, 1 - 2 * _b]])
_W = np.array([0.223381589678011] * 3 + [0.109951743655322] * 3)
_GX, _GW = (np.polynomial.legendre.leggauss(3)[0] + 1) / 2, np.polynomial.legendre.leggauss(3)[1] / 2


def matrix(local, rows, cols, shape):
    r, c = np.repeat(rows[:, :, None], cols.shape[1], 2), np.repeat(cols[:, None, :], rows.shape[1], 1)
    return coo_matrix((local.ravel(), (r.ravel(), c.ravel())), shape=shape).tocsr()


class Elements:
    """Quadratic velocity / linear density elements on a triangle mesh, with the edges and outward normals of the panels."""

    def __init__(self, xy, tri, P):
        tri = np.array(tri, int)
        A2 = lambda t: (xy[t[:, 1]] - xy[t[:, 0]])[:, 0] * (xy[t[:, 2]] - xy[t[:, 0]])[:, 1] - (xy[t[:, 1]] - xy[t[:, 0]])[:, 1] * (xy[t[:, 2]] - xy[t[:, 0]])[:, 0]
        flip = A2(tri) < 0
        tri[flip] = tri[flip][:, [0, 2, 1]]
        area, NV, K = A2(tri) / 2, len(xy), len(tri)
        # mid-edge nodes
        E = np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), 1)
        ue, inv = np.unique(E, axis=0, return_inverse=True)
        inv = np.asarray(inv).ravel()
        dof, N2 = np.concatenate([tri, NV + inv.reshape(3, K).T], 1), NV + len(ue)
        mid = {(int(a), int(b)): NV + i for i, (a, b) in enumerate(ue)}
        grad = np.stack([np.stack([xy[tri[:, (i + 1) % 3], 1] - xy[tri[:, (i + 2) % 3], 1], xy[tri[:, (i + 2) % 3], 0] - xy[tri[:, (i + 1) % 3], 0]], 1)
                         for i in range(3)], 1) / (2 * area)[:, None, None]                     # (K, 3, 2) of the barycentrics
        l0, l1, l2 = _BARY.T
        phi = np.stack([l0 * (2 * l0 - 1), l1 * (2 * l1 - 1), l2 * (2 * l2 - 1), 4 * l0 * l1, 4 * l1 * l2, 4 * l2 * l0], 1)
        dl = np.zeros((6, 6, 3))                                                                 # d phi / d barycentric
        for i in range(3):
            dl[:, i, i] = 4 * _BARY[:, i] - 1
            j = (i + 1) % 3
            dl[:, 3 + i, i], dl[:, 3 + i, j] = 4 * _BARY[:, j], 4 * _BARY[:, i]
        dphi = np.einsum("qil,klx->kqix", dl, grad)
        w = _W * area[:, None]
        key = {(round(p[0], 9), round(p[1], 9)): i for i, p in enumerate(xy)}
        a = np.array([key[round(p[0], 9), round(p[1], 9)] for p in P["p0"]])
        b = np.array([key[round(p[0], 9), round(p[1], 9)] for p in P["p1"]])
        m = np.array([mid[min(i, j), max(i, j)] for i, j in zip(a, b)])
        L = np.hypot(*(xy[b] - xy[a]).T)
        nor = np.stack([(xy[b] - xy[a])[:, 1], -(xy[b] - xy[a])[:, 0]], 1) / L[:, None]
        centre = np.zeros_like(xy[a])
        owner = {tuple(sorted(e)): k % K for k, e in enumerate(E.tolist())}
        centre = xy[tri[[owner[tuple(sorted((int(i), int(j))))] for i, j in zip(a, b)]]].mean(1)
        nor[((xy[a] - centre) * nor).sum(1) < 0] *= -1
        edge_v, edge_u = np.stack([a, b], 1), np.stack([a, b, m], 1)
        q1 = np.stack([1 - _GX, _GX], 1)
        q2 = np.stack([(1 - _GX) * (1 - 2 * _GX), _GX * (2 * _GX - 1), 4 * _GX * (1 - _GX)], 1)
        self.xy = xy
        self.tri, self.area, self.NV, self.N2, self.K, self.dof, self.grad, self.phi, self.dphi, self.w, self.a, self.b, self.m, self.L, self.nor, self.edge_v, self.edge_u, self.q1, self.q2 = tri, area, NV, N2, K, dof, grad, phi, dphi, w, a, b, m, L, nor, edge_v, edge_u, q1, q2
        at = {}
        for k in range(len(a)):
            for node in (a[k], b[k], m[k]):
                at.setdefault(int(node), []).append(k)
        self.at = at


def solve(geometry, mesh_size, gates, *, rate=RATE_EIRENE, zeta_pump=0.3, absorbance=None, inertia=True, tol=1e-8, outer=60, relax=1.0, start=None):
    """gates: label -> {"n": [m^-3], "T": 300}. start: result on the same
    mesh. Returns n, u per triangle, fractions, balance, Picard history, time."""
    t0 = time.perf_counter()
    refuse_plates(geometry, "fluid.py")
    P, xy, tri, _ = build_mesh(geometry, mesh_size)
    el, label = Elements(xy, tri, P), P["label"]
    tri, area, NV, N2, K, dof, grad, phi, dphi, w, a, b, m, L, nor, edge_v, edge_u, q1, q2 = (el.tri, el.area, el.NV, el.N2, el.K, el.dof, el.grad, el.phi, el.dphi, el.w,
        el.a, el.b, el.m, el.L, el.nor, el.edge_v, el.edge_u, el.q1, el.q2)
    n0, v0 = max(g["n"] for g in gates.values()), np.sqrt(2 * K_B * 300 / M_D2)
    mu = v0 / (2 * rate * n0)

    G = np.einsum("kq,kqix,kqjy->kijxy", w, dphi, dphi, optimize=True)
    lap = G[..., 0, 0] + G[..., 1, 1]
    # (grad u + grad u^T - 2/3 div u) : grad v
    visc = [[matrix(mu * (lap * (x == y) + G[..., y, x] - 2 / 3 * G[..., x, y]), dof, dof, (N2, N2)) for y in range(2)] for x in range(2)]
    press = [matrix(-0.5 * np.einsum("kq,kqi,qj->kij", w, dphi[..., x], _BARY), dof, tri, (N2, NV)) for x in range(2)]
    # boundary
    zeta = panel_zeta(P, zeta_pump, complete_absorbance(P, absorbance, zeta_pump))
    n_in = np.zeros(len(a))
    for g, v in gates.items():
        n_in[label == g] = v["n"] / n0
    opening = zeta > 0
    eps, n_res = np.where(opening, jump(np.where(opening, zeta, 1)), np.inf), np.where(opening, n_in / np.where(opening, zeta, 1), 0)
    out = matrix(np.einsum("k,q,qi,qj->kij", L / eps, _GW, q1, q1), edge_v, edge_v, (NV, NV))       # outflow of a density
    feed = np.bincount(edge_v.ravel(), np.repeat(L / eps * n_res / 2, 2), NV)
    # fixed normal velocity: every boundary node with its one or two normals
    at = el.at
    n, u = (np.ones(NV), np.zeros((N2, 2))) if start is None else start["state"]
    hist = []
    for _ in range(outer):
        nq = np.einsum("qj,kj->kq", _BARY, n[tri])
        div = [matrix(np.einsum("kq,kq,ki,qj->kij", w, nq, grad[..., x], phi), tri, dof, (NV, N2)) for x in range(2)]
        A = [[visc[x][y].copy() for y in range(2)] for x in range(2)]
        if inertia:
            uq = np.einsum("qj,kjx->kqx", phi, u[dof])
            C = matrix(np.einsum("kq,kq,kqx,qi,kqjx->kij", w, nq, uq, phi, dphi, optimize=True), dof, dof, (N2, N2))
            A[0][0], A[1][1] = A[0][0] + C, A[1][1] + C
        nb = np.einsum("qj,kj->kq", q1, n[edge_v])
        for x in range(2):
            for y in range(2):
                tt = (x == y) - nor[:, x] * nor[:, y]
                A[x][y] = A[x][y] + matrix(np.einsum("k,q,kq,qi,qj->kij", L * tt, _GW, nb / (2 * SLIP), q2, q2, optimize=True), edge_u, edge_u, (N2, N2))
        S = bmat([[A[0][0], A[0][1], press[0]], [A[1][0], A[1][1], press[1]], [div[0], div[1], -out]]).tocsr()
        rhs = np.concatenate([np.zeros(2 * N2), -feed])
        # turn the momentum equations at the boundary into normal and tangent; the normal one becomes u.n = J / n
        nodal = {**{int(i): n[i] for i in np.unique(edge_v)}, **{int(i): (n[p] + n[q]) / 2 for i, p, q in zip(m, a, b)}}
        r, c, d, drop, value = [], [], [], [], []
        for node, ks in at.items():
            un = [(1 - n_res[k] / max(nodal[node], 1e-9)) / eps[k] if opening[k] else 0.0 for k in ks]
            N = nor[ks]
            if len(ks) == 2 and abs(N[0, 0] * N[1, 1] - N[0, 1] * N[1, 0]) > CORNER:
                sol = np.linalg.solve(N, un)
                for x in range(2):
                    drop.append(node + x * N2); value.append(sol[x]); r.append(node + x * N2); c.append(node + x * N2); d.append(1.0)
            else:
                e = N.mean(0) / np.hypot(*N.mean(0))
                drop.append(node); value.append(np.mean(un))
                r += [node, node]; c += [node, node + N2]; d += [e[0], e[1]]                 # row "node": normal
                r += [node + N2, node + N2]; c += [node, node + N2]; d += [-e[1], e[0]]        # row "node + N2": tangent
        nd = np.array(list(at))
        free = np.ones(2 * N2 + NV)
        free[nd] = free[nd + N2] = 0
        R = diags(free).tocsr() + coo_matrix((d, (r, c)), shape=S.shape).tocsr()
        S = R @ S @ R.T                                                                     # unknowns also normal / tangent
        rhs = R @ rhs
        fixed = np.zeros(S.shape[0], bool); fixed[drop] = True
        g = np.zeros(S.shape[0]); g[drop] = value
        rhs = rhs - S @ g
        x = g.copy()
        keep = np.flatnonzero(~fixed)
        x[keep] = splu(S[keep][:, keep].tocsc()).solve(rhs[keep])
        x = R.T @ x
        un, nn = np.stack([x[:N2], x[N2:2 * N2]], 1), x[2 * N2:]
        hist.append(max(np.abs(nn - n).max(), np.abs(un - u).max()))
        n, u = n + relax * (nn - n), u + relax * (un - u)
        if hist[-1] < tol:
            break
        if not np.isfinite(hist[-1]) or n.min() <= 0:
            raise RuntimeError(f"no solution: change {hist[-1]:.1e}, lowest density {n.min():.2f}")
    J = L / eps * ((n[a] + n[b]) / 2 - n_res) * np.where(opening, 1, 0)
    J[~opening] = 0
    into = n_in * L / (2 * np.sqrt(np.pi))
    frac = {"pumped": J[label == "pump"].sum() / into.sum(), **{g: (J + into)[label == g].sum() / into.sum() for g in gates}}
    phic = np.array([-1 / 9] * 3 + [4 / 9] * 3)
    return {"n": n[tri].mean(1) * n0, "u": np.einsum("j,kjx->kx", phic, u[dof]) * v0, "fractions": frac, "balance": sum(frac.values()),
            "area": area, "nodes": xy, "tri": tri, "state": (n, u), "history": hist, "time": time.perf_counter() - t0}
