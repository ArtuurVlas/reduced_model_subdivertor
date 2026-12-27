"""Fluid acceleration of the kinetic solver (synthetic acceleration, the idea of GSIS), used as a preconditioner for GMRES.

GMRES solves x - K x = r (x: moments per cell corner and re-emission per panel; K: one flight). The rest of the error after the
flight, d = K (r + d), obeys the conservation laws with sources nu r. Here d is estimated with the linear fluid equations
(Oseen flow and heat transport around the present solution, BGK coefficients, velocity slip, temperature jump, partly absorbing openings):
    div m = nu r_n,   u.grad m + grad p - div sigma(m) = nu r_m,   div q + 5/4 n u.grad theta = nu (3/4 r_theta - 1/2 r_n),
and the preconditioner returns r + d. The converged solution is that of the kinetic solver, whatever the quality of d.
Differs from published GSIS: no stress and heat flux from the kinetic solution are carried into the fluid equations; GMRES corrects.
"""
import numpy as np
from scipy.sparse import bmat, coo_matrix, diags
from scipy.sparse.linalg import splu

from collisions.fluid import CORNER, SLIP, _BARY, _GW, Elements, jump, matrix



class Accelerator:
    def __init__(self, mesh, zeta, prandtl=1.0):
        self.pr, self.t_jump = prandtl, 1.302 / prandtl      # 1.302 BGK, 1.954 Shakhov
        n = mesh.B if getattr(mesh, "plate", None) is None else mesh.B - 2 * (mesh.panels["label"] == "plate back").sum()
        self.n, zeta = n, zeta[:n]                  # the fluid does not see plates: only the preconditioner gets worse, not the solution
        self.el, self.zeta = Elements(mesh.xy, mesh.tri, {k: mesh.panels[k][:n] for k in ("p0", "p1")}), zeta
        assert np.array_equal(self.el.tri, mesh.tri)

    def update(self, sig, m):
        """sig: collision rate / v0 per cell [1/m]; m (K,6): moments per cell the equations are linearised around: density, temperature, flow."""
        n = np.maximum(m[:, 0], 1e-6)
        u = m[:, 1:3] / n[:, None]
        T = np.maximum(1 + m[:, 3] / n - 2 / 3 * (u**2).sum(1), 0.05)
        e = self.el
        to_v = lambda f: np.bincount(e.tri.ravel(), np.repeat(f * e.area, 3), e.NV) / np.bincount(e.tri.ravel(), np.repeat(e.area, 3), e.NV)
        self.T, self.Tv = T, to_v(T)
        N2, NV, visc = e.N2, e.NV, T / (2 * np.maximum(sig, 1e-6))
        self.sig, zeta = sig, self.zeta
        G = np.einsum("kq,kqix,kqjy->kijxy", e.w * visc[:, None], e.dphi, e.dphi, optimize=True)
        lap = G[..., 0, 0] + G[..., 1, 1] + np.einsum("kq,qi,kqjx,kx->kij", e.w, e.phi, e.dphi, u, optimize=True)      # + momentum carried by the flow
        A = [[matrix(lap * (x == y) + G[..., y, x] - 2 / 3 * G[..., x, y], e.dof, e.dof, (N2, N2)) for y in range(2)] for x in range(2)]
        for x in range(2):
            for y in range(2):
                tt = (x == y) - e.nor[:, x] * e.nor[:, y]
                A[x][y] = A[x][y] + matrix(np.einsum("k,q,qi,qj->kij", e.L * tt / (2 * SLIP), _GW, e.q2, e.q2), e.edge_u, e.edge_u, (N2, N2))
        press = [matrix(-np.einsum("kq,kqi,qj->kij", e.w, e.dphi[..., x], _BARY), e.dof, e.tri, (N2, NV)) for x in range(2)]
        div = [matrix(np.einsum("kq,ki,qj->kij", e.w, e.grad[..., x], e.phi), e.tri, e.dof, (NV, N2)) for x in range(2)]
        self.open = zeta > 0
        self.g = np.where(self.open, 1 / jump(np.where(self.open, zeta, 1)), 0)                # J = g (2 p / sqrt(T) - n_res)
        self.gp = self.g / np.sqrt((self.Tv[e.a] + self.Tv[e.b]) / 2)
        out = matrix(np.einsum("k,q,qi,qj->kij", 2 * e.L * self.gp, _GW, e.q1, e.q1), e.edge_v, e.edge_v, (NV, NV))
        S = bmat([[A[0][0], A[0][1], press[0]], [A[1][0], A[1][1], press[1]], [div[0], div[1], -out]]).tocsr()
        # boundary nodes: normal flow m.n = g (2 p - n_res) + injection; a row that also contains the pressure
        r, c, d, rows = [], [], [], []
        pr, pc, pv = [], [], []
        self.pin = []
        weight = {**{int(i): [(int(i), 1.0)] for i in np.unique(e.edge_v)}, **{int(i): [(int(p), .5), (int(q), .5)] for i, p, q in zip(e.m, e.a, e.b)}}
        for node, ks in e.at.items():
            N = e.nor[ks]
            if len(ks) == 2 and abs(N[0, 0] * N[1, 1] - N[0, 1] * N[1, 0]) > CORNER:
                inv = np.linalg.inv(N)
                for x in range(2):
                    row = node + x * N2
                    rows.append(row); pr.append(row); pc.append(row); pv.append(1.0)
                    for k, f in zip(ks, inv[x]):
                        self.pin.append((row, k, f))
                        for q, h in weight[node]:
                            pr.append(row); pc.append(2 * N2 + q); pv.append(-2 * f * h * self.gp[k])
            else:
                t = N.mean(0) / np.hypot(*N.mean(0))
                rows.append(node); pr += [node, node]; pc += [node, node + N2]; pv += [t[0], t[1]]
                for k in ks:
                    self.pin.append((node, k, 1 / len(ks)))
                    for q, h in weight[node]:
                        pr.append(node); pc.append(2 * N2 + q); pv.append(-2 * h * self.gp[k] / len(ks))
                r += [node + N2, node + N2]; c += [node, node + N2]; d += [-t[1], t[0]]
        nd = np.array(list(e.at))
        keep = np.ones(2 * N2 + NV)
        keep[nd] = keep[nd + N2] = 0
        self.R = diags(keep).tocsr() + coo_matrix((d, (r, c)), shape=S.shape).tocsr()
        self.flow = splu((self.R @ S + coo_matrix((pv, (pr, pc)), shape=S.shape).tocsr()).tocsc())
        i, k, f = zip(*self.pin)
        self.P = coo_matrix((f, (i, k)), shape=(S.shape[0], len(zeta))).tocsr()
        # heat: q = -(5/4) (n / (2 sig)) grad theta, wall: q.n = (5/8) n theta / self.t_jump
        nv = to_v(n)
        self.nv = nv
        H = matrix(np.einsum("k,kix,kjx->kij", 1.25 / self.pr * n * visc * e.area, e.grad, e.grad), e.tri, e.tri, (NV, NV))
        H = H + matrix(np.einsum("k,kjx,kx,i->kij", 1.25 * e.area / 3, e.grad, m[:, 1:3], np.ones(3)), e.tri, e.tri, (NV, NV))      # heat carried by the flow
        nb = (nv[e.a] + nv[e.b]) / 2
        H = H + matrix(np.einsum("k,q,qi,qj->kij", e.L * 0.625 * nb / self.t_jump, _GW, e.q1, e.q1), e.edge_v, e.edge_v, (NV, NV))
        self.heat = splu(H.tocsc())

    def __call__(self, z):
        e, K = self.el, self.el.K
        r, rb = z[:18 * K].reshape(K, 3, 6), z[18 * K:18 * K + self.n]
        N2, NV = e.N2, e.NV
        rq = np.einsum("qi,kix->kqx", _BARY, r) * (e.w * self.sig[:, None])[..., None]           # nu r at the quadrature points
        to_v = lambda f: np.bincount(e.tri.ravel(), np.einsum("kq,qi->ki", f, _BARY).ravel(), NV)
        theta = self.heat.solve(to_v(0.75 * rq[..., 3] + (0.75 - 1.25 * self.T[:, None]) * rq[..., 0]))
        b = np.zeros(2 * N2 + NV)
        for x in range(2):
            b[x * N2:(x + 1) * N2] = np.bincount(e.dof.ravel(), np.einsum("kq,qi->ki", rq[..., 1 + x], e.phi).ravel(), N2)
        # flow out of the gas through the panel, apart from g 2 p: openings -g n_res, walls minus what is injected
        res = np.where(self.open, rb / np.where(self.open, self.zeta, 1), 0)
        J0 = np.where(self.open, -self.g * res, -rb / (2 * np.sqrt(np.pi)))
        b[2 * N2:] = -to_v(rq[..., 0]) + np.bincount(e.edge_v.ravel(), np.repeat(e.L * J0 / 2, 2), NV)
        x = self.flow.solve(self.R @ b + self.P @ J0)
        m, p = np.stack([x[:N2], x[N2:2 * N2]], 1), x[2 * N2:]
        nt = self.nv * theta
        dn = (2 * p - nt) / self.Tv
        nt = nt + (self.Tv - 1) * dn                # change of n (T - 1)
        d = np.concatenate([dn[e.tri][..., None], m[e.tri], nt[e.tri][..., None], np.zeros((K, 3, 2))], 2)
        nb = (dn[e.a] + dn[e.b]) / 2 + (nt[e.a] + nt[e.b]) / 4
        # a wall that emits rb more than it receives has a density jump of jump(1) times the net flux in front of it
        J = self.gp * (p[e.a] + p[e.b]) + J0
        arr = np.where(self.open, (2 * np.sqrt(np.pi) * J + rb) / np.where(self.open, self.zeta, 1),
                       nb - (1 - jump(1.0) / (2 * np.sqrt(np.pi))) * rb)
        return z + np.concatenate([d.ravel(), (1 - self.zeta) * arr, np.zeros(len(z) - 18 * K - self.n)])
