"""Lid-driven cavity, linearised BGK: shear on the lid D and vortex flow G against the integro-moment values
(Varoutis, Valougeorgis, Sharipov 2008, as printed in Rana et al. 2013, Tables 1-2)."""
import sys, time, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from scipy.sparse.linalg import LinearOperator, gmres
from collisions.moc import Tracks, speed_quadrature
from radiosity.mesh import build_mesh
from radiosity.geometry import box_geometry
ref = {0: ("0.685", ""), 1: ("0.620-0.631", "0.104-0.106"), 2: ("0.580-0.592", "0.111-0.112"), 5: ("0.502-0.507", "0.127-0.128"), 10: ("0.415-0.417", "0.143-0.145")}
h, D, S = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
panels, nodes, tri, _ = build_mesh(box_geometry(1.0, 1.0, (0.0, 0.3), (0.7, 1.0)), h)
tr = Tracks(nodes, tri, panels, D, h / 8); K, B = tr.K, tr.B; c, q = speed_quadrature(S)
lid = panels["normal"][:, 1] < -0.5
unit = 1 / (2 * np.sqrt(np.pi)); one = np.ones(B)
# emission of the lid per unit lid speed: 2 c.U in the directions of both sweeps
e = np.concatenate([tr.cs, -tr.cs]); gin = np.zeros((B, 2 * D, S)); gin[lid] = 2 * e[None, :, None] * c
cen = nodes[tri].mean(1)
for delta in map(float, sys.argv[4:]):
    t = time.time(); tau = (delta * tr.seg_len).astype(np.float32)
    def op(x, g=None):
        m, a, _ = tr.sweep(x[:4 * K].reshape(K, 4).copy(), x[4 * K:].copy(), one, tau, c, q, g)
        return np.concatenate([m.ravel(), a / unit])
    b = op(np.zeros(4 * K + B), gin); n = [0]
    x, info = gmres(LinearOperator((4 * K + B,) * 2, matvec=lambda z: z - op(z), dtype=float), b, rtol=1e-6, restart=100, maxiter=5,
                    callback=lambda _: n.__setitem__(0, n[0] + 1), callback_type="pr_norm")
    # closed box: the mean density is free; the uniform gas (n = 1, emission 1) is taken out
    uni = np.concatenate([np.tile([1.0, 0, 0, 0], K), one]); x = x - uni * np.average(x[:4 * K:4], weights=tr.area)
    op(x, gin); L = panels["length"][lid]
    # shear = momentum arriving - emitted (flux n0 v0 / (2 sqrt pi) x lid speed), in units p0 = n0 m v0^2 / 2
    Dl = 2 * np.average(unit - tr.arrM[lid, 0], weights=L)
    m = x[:4 * K].reshape(K, 4); s = abs(cen[:, 0] - .5) < 2 * h
    ye = np.linspace(0, 1, 26); iy = np.digitize(cen[s, 1], ye) - 1; w = tr.area[s]
    G = np.nansum(np.abs(np.bincount(iy, w * m[s, 1], 25) / np.bincount(iy, w, 25))) / 25
    print("delta %4g  D %.4f (%s)  G %.4f (%s)  gmres %d  %.1f s  cells %d" % (delta, Dl, ref[delta][0], G, ref[delta][1], n[0], time.time() - t, K), flush=True)
