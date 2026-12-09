import numpy as np
import pytest
from scipy.integrate import dblquad

from radiosity.constants import K_B, M_D2
from radiosity.mesh import build_box_panels, panels_from_segments
from radiosity.moments import direction_kernels, gate_moments, wall_moments

T = 300.0
N_DENS = 1e19
BETA = M_D2 / (2 * K_B * T)
VTH = 1 / np.sqrt(BETA)
VBAR = np.sqrt(8 * K_B * T / (np.pi * M_D2))
POINTS = np.array([[0.25, 0.25], [0.02, 0.48], [0.4, 0.05]])


def comp(V, n=N_DENS, T=T):
    return {"n": n, "T": T, "V": np.asarray(V, dtype=float)}


def relabel(panels, label):
    p = dict(panels)
    p["label"] = np.full(len(panels["label"]), label)
    return p


@pytest.mark.parametrize("phi", [0.7, 2.5])
def test_kernels_match_bruteforce(phi):
    c = comp((0.6 * VTH, -0.9 * VTH, 0.4 * VTH))
    e = np.array([np.cos(phi), np.sin(phi)])
    U, Vz = c["V"][:2], c["V"][2]
    f = lambda w, vz: N_DENS * (BETA / np.pi) ** 1.5 * np.exp(-BETA * (np.sum((w * e - U) ** 2) + (vz - Vz) ** 2))
    wmax, L = max(U @ e, 0) + 12 * VTH, 12 * VTH
    bf = lambda psi: dblquad(lambda vz, w: w * psi(w, vz) * f(w, vz), 0, wmax,
                             lambda w: Vz - L, lambda w: Vz + L, epsabs=0, epsrel=1e-11)[0]
    k = direction_kernels(e[None, :], c)
    m = M_D2
    expected = {"dens": bf(lambda w, vz: 1.0), "flux_par": bf(lambda w, vz: w),
                "flux_z": bf(lambda w, vz: vz), "mom_par": bf(lambda w, vz: m * w * w),
                "mom_zz": bf(lambda w, vz: m * vz * vz), "mom_parz": bf(lambda w, vz: m * w * vz)}
    for key, ref in expected.items():
        assert k[key][0] == pytest.approx(ref, rel=1e-8), key


def test_closed_box_equilibrium():
    panels = relabel(build_box_panels(0.05), "wall")
    J = np.full(len(panels["length"]), 1e21)
    n, nu, Mom = wall_moments(POINTS, panels, J, T)
    assert np.allclose(n, 4 * 1e21 / VBAR, rtol=1e-10, atol=0)
    assert np.all(np.abs(nu) < 1e-6 * 1e21)
    p = n * K_B * T
    for i in range(3):
        assert np.allclose(Mom[:, i, i], p, rtol=1e-10, atol=0)
    off = Mom - Mom * np.eye(3)
    assert np.all(np.abs(off) < 1e-10 * p[:, None, None])


def test_gate_at_rest_equals_wall():
    seg = ([[0.35, 0.5]], [[0.0, 0.5]])
    gate = panels_from_segments(*seg, ["gate1"])
    wall = panels_from_segments(*seg, ["wall"])
    g = gate_moments(POINTS, gate, {"gate1": [comp((0, 0, 0))]})
    w = wall_moments(POINTS, wall, np.array([N_DENS * VBAR / 4]), T)
    for a, b in zip(g, w):
        assert np.allclose(a, b, rtol=1e-8, atol=1e-8 * np.abs(b).max())


def test_Vz_changes_only_z_parts():
    panels = build_box_panels(0.05)
    g0 = {"gate1": [comp((400.0, -500.0, 0.0))], "gate2": [comp((400.0, -500.0, 0.0))]}
    g1 = {"gate1": [comp((400.0, -500.0, 300.0))], "gate2": [comp((400.0, -500.0, 300.0))]}
    n0, nu0, M0 = gate_moments(POINTS, panels, g0)
    n1, nu1, M1 = gate_moments(POINTS, panels, g1)
    assert np.allclose(n0, n1, rtol=1e-14, atol=0)
    assert np.allclose(nu0[:, :2], nu1[:, :2], rtol=1e-14, atol=0)
    assert np.allclose(M0[:, :2, :2], M1[:, :2, :2], rtol=1e-14, atol=0)
    assert np.all(nu0[:, 2] == 0) and np.all(nu1[:, 2] > 0)
    assert np.all(M1[:, 2, 2] > M0[:, 2, 2])


def test_gate_without_inflow():
    panels = build_box_panels(0.05)
    c = comp((400.0, -500.0, 0.0))
    ref = gate_moments(POINTS, panels, {"gate1": [c]})
    for gates in ({"gate1": [c], "gate2": []}, {"gate1": [c], "gate2": [comp((0, 0, 0), n=0.0)]}):
        out = gate_moments(POINTS, panels, gates)
        for a, b in zip(out, ref):
            assert np.all(np.isfinite(a))
            assert np.allclose(a, b, rtol=1e-14, atol=0)


def test_strong_drift_near_gate():
    panels = build_box_panels(0.05)
    gates = {"gate1": [comp((3 * VTH, -3 * VTH, 0.0))]}
    x = np.array([[0.08, 0.49]])
    lo = gate_moments(x, panels, gates, n_gauss=64)
    hi = gate_moments(x, panels, gates, n_gauss=512)
    for a, b in zip(lo, hi):
        assert np.allclose(a, b, rtol=1e-6, atol=1e-6 * np.abs(b).max())


def test_flux_kernel_equals_gate_source_G():
    # A K_2 is the speed-integrated distribution G(alpha) of the gate source (gatesource.py)
    from radiosity.gatesource import G_alpha
    normal, tangent = np.array([0.0, -1.0]), np.array([-1.0, 0.0])
    c = comp((700.0, -400.0, 250.0))
    alpha = np.linspace(-1.5, 1.5, 9)
    e = np.cos(alpha)[:, None] * normal + np.sin(alpha)[:, None] * tangent
    assert np.allclose(direction_kernels(e, c)["flux_par"], G_alpha(alpha, c, normal, tangent),
                       rtol=1e-12, atol=0)


# ---- Task 3: moments at points, on the mesh, per cell ---------------------------------

from radiosity.moments import cell_average, moments, moments_on_mesh
from radiosity.solver import run_model

DRIFT = {"gate1": [comp((600.0, -600.0, 300.0))], "gate2": [comp((600.0, -600.0, 300.0))]}
INSIDE = np.array([[0.25, 0.25], [0.05, 0.45], [0.4, 0.1], [0.45, 0.48], [0.1, 0.02]])


def test_no_pump_uniform_maxwellian():
    r = run_model(0.02, 0.0)                     # gates at rest, 300 K, n = 1e19
    m = moments(INSIDE, r)
    assert np.allclose(m["n"], 1e19, rtol=1e-6, atol=0)
    assert np.allclose(m["T"], 300.0, rtol=1e-8, atol=0)
    assert np.all(np.linalg.norm(m["u"], axis=1) < 1e-3)
    assert np.allclose(m["p"], m["n"] * K_B * 300.0, rtol=1e-6, atol=0)
    assert m["P"].shape == (5, 3, 3) and m["nu"].shape == (5, 3)


@pytest.mark.parametrize("gates", [None, DRIFT], ids=["rest", "drift"])
def test_particle_conservation_through_cuts(gates):
    r = run_model(0.02, 0.3, gates)
    xq, wq = np.polynomial.legendre.leggauss(40)
    seg = np.arange(10) * 0.05
    x = (seg[:, None] + 0.025 * (1 + xq[None, :])).ravel()      # 10 segments x 40 points
    w = np.tile(0.025 * wq, 10)
    for y in (0.1, 0.25, 0.4):
        m = moments(np.column_stack([x, np.full_like(x, y)]), r)
        down = -w @ m["nu"][:, 1]
        assert down == pytest.approx(r["pumped"], rel=1e-3), y


def test_moments_on_mesh_boundary_finite():
    m = moments_on_mesh(run_model(0.05))
    assert len(m["n"]) == len(m["nodes"]) and m["triangles"].shape[1] == 3
    for key in ("n", "T", "p"):
        assert np.all(np.isfinite(m[key])), key
    assert np.all(m["n"] > 0)


def test_cell_average_shapes_and_uniform_case():
    c = cell_average(run_model(0.05, 0.0), nx=4, ny=5)
    assert c["n"].shape == (20,) and c["u"].shape == (20, 3)
    assert len(c["x_edges"]) == 5 and len(c["y_edges"]) == 6
    assert np.allclose(c["n"], 1e19, rtol=1e-6, atol=0)
    assert np.allclose(c["T"], 300.0, rtol=1e-6, atol=0)


# ---- final review fixes ------------------------------------------------------------

ON_BOUNDARY = np.array([[0.25, 0.5], [0.07, 0.5], [0.42, 0.5], [0.5, 0.25], [0.0, 0.25],
                        [0.25, 0.0], [0.0, 0.0], [0.5, 0.0], [0.5, 0.5], [0.0, 0.5], [0.15, 0.5]])


def test_points_on_boundary_are_limits_from_inside():
    # top wall, gates, right/left wall, pump and all corners: no pump, gates at rest -> uniform
    m = moments(ON_BOUNDARY, run_model(0.02, 0.0))
    assert np.allclose(m["n"], 1e19, rtol=1e-6, atol=0)
    assert np.allclose(m["T"], 300.0, rtol=1e-6, atol=0)
    assert np.all(np.linalg.norm(m["u"], axis=1) < 1e-2)


def test_boundary_point_equals_point_just_inside_with_strong_drift():
    gates = {"gate1": [comp((0.0, -2000.0, 0.0))], "gate2": [comp((0.0, -2000.0, 0.0))]}
    r = run_model(0.02, 0.3, gates)
    on = np.array([[0.25, 0.5], [0.07, 0.5], [0.5, 0.25]])
    inside = on + 1e-7 * (np.array([0.25, 0.25]) - on) / np.linalg.norm([0.25, 0.25] - on, axis=1)[:, None]
    a, b = moments(on, r), moments(inside, r)
    for key in ("n", "T"):
        assert np.allclose(a[key], b[key], rtol=1e-4, atol=0), key
    assert np.allclose(a["u"], b["u"], rtol=0, atol=0.1)


def test_points_outside_box_raise():
    with pytest.raises(ValueError, match="outside"):
        moments(np.array([[0.25, 0.25], [0.6, 0.25]]), run_model(0.05))


def test_moments_use_result_T_wall():
    r = run_model(0.05, 0.3, DRIFT, T_wall=600.0)
    m = moments(INSIDE, r)
    wn = wall_moments(INSIDE, r["panels"], r["J"], 600.0)[0]
    gn = gate_moments(INSIDE, r["panels"], r["gates"])[0]
    np.testing.assert_allclose(m["n"], wn + gn, rtol=1e-12)


def test_uniform_maxwellian_at_600K():
    # no pump, gates at rest at T_wall: a uniform Maxwellian at 600 K everywhere (item 6, check 2)
    g = {"n": 1e19, "T": 600.0, "V": np.zeros(3)}
    gates = {"gate1": [g], "gate2": [dict(g)]}
    r = run_model(0.02, 0.0, gates, T_wall=600.0)
    m = moments(INSIDE, r)
    assert np.allclose(m["n"], 1e19, rtol=1e-6, atol=0)
    assert np.allclose(m["T"], 600.0, rtol=1e-8, atol=0)
    assert np.allclose(cell_average(r, nx=2, ny=2)["T"], 600.0, rtol=1e-6, atol=0)
    mesh = moments_on_mesh(run_model(0.05, 0.0, gates, T_wall=600.0))
    assert np.allclose(mesh["T"], 600.0, rtol=1e-6, atol=0)


def test_old_T_wall_arguments_fail_loudly():
    r = run_model(0.05)
    with pytest.raises(TypeError):
        moments(INSIDE, r, 600.0)
    with pytest.raises(TypeError):
        moments_on_mesh(r, 600.0)
    with pytest.raises(TypeError):
        cell_average(r, 4, 4, 4, 600.0)


# ---- wall temperature per segment ---------------------------------------------

MIXED = {"pump": 77.0, "right": 450.0, "top": 300.0, "left": 300.0}


def test_wall_moments_per_panel():
    r = run_model(0.05)
    p, J = r["panels"], r["J"]
    right = p["segment"] == "right"
    T_panel = np.where(right, 600.0, 300.0)
    whole = wall_moments(INSIDE, p, J, T_panel)
    parts = [a + b for a, b in zip(wall_moments(INSIDE, p, J * right, 600.0),
                                   wall_moments(INSIDE, p, J * ~right, 300.0))]
    for w, s in zip(whole, parts):
        np.testing.assert_allclose(w, s, rtol=1e-12, atol=1e-12 * np.abs(s).max())


def test_uniform_table_equals_number():
    a = moments_on_mesh(run_model(0.05, T_wall=450.0))
    b = moments_on_mesh(run_model(0.05, T_wall={s: 450.0 for s in MIXED}))
    for key in ("n", "u", "T", "p"):
        assert np.array_equal(a[key], b[key]), key


def test_mixed_walls_finite():
    m = moments_on_mesh(run_model(0.05, T_wall=MIXED))
    for key in ("n", "T", "p"):
        assert np.all(np.isfinite(m[key])), key


# ---- arbitrary polygon geometry ---------------------------------------------------

from pathlib import Path

from radiosity.geometry import load_geometry

ROOT = Path(__file__).resolve().parents[1]
GEO = {"step": load_geometry(ROOT / "geometries/step.toml"),
       "jt60sa": load_geometry(ROOT / "geometries/jt60sa_subdivertor.toml")}


@pytest.mark.parametrize("g", ["step", "jt60sa"])
def test_uniform_maxwellian(g):
    # no pump, both gates at rest, 300 K, 1e19: uniform everywhere, also behind corners
    geo = GEO[g]
    r = run_model(0.02, 0.0, geometry=geo)
    pts = (np.array([[0.1, 0.1], [0.3, 0.1], [0.1, 0.35], [0.05, 0.3], [0.19, 0.21]])
           if g == "step" else geo["probe"][None, :] + np.array([[0, 0], [0.05, 0.05], [-0.03, 0.02]]))
    # the moments themselves: with exactly uniform wall J the sum is exact
    J0 = 1e19 * VBAR / 4
    m = moments(pts, {**r, "J": np.full(len(r["J"]), J0)})
    assert np.allclose(m["n"], 1e19, rtol=1e-12, atol=0)
    assert np.allclose(m["T"], 300.0, rtol=1e-12, atol=0)
    assert np.all(np.linalg.norm(m["u"], axis=1) < 1e-9)
    # the whole model: on JT-60SA J is uniform only to ~1e-4 at mesh 0.02 (Gauss along the
    # gate over shadow kinks in the gate factors), so the tolerance follows that
    tol = 1e-6 if g == "step" else 1e-3
    m = moments(pts, r)
    assert np.allclose(m["n"], 1e19, rtol=tol, atol=0)
    assert np.allclose(m["T"], 300.0, rtol=1e-8, atol=0)
    assert np.all(np.linalg.norm(m["u"], axis=1) < 1e3 * tol)


@pytest.mark.parametrize("g", ["step", "jt60sa"])
def test_moments_on_mesh_finite(g):
    # every node of the geometry's mesh, reflex corners included (limit from inside)
    m = moments_on_mesh(run_model(0.02, 0.3, DRIFT, geometry=GEO[g]))
    assert len(m["n"]) == len(m["nodes"])
    for key in ("n", "T", "p", "u"):
        assert np.all(np.isfinite(m[key])), key
    assert np.all(m["n"] > 0)


def test_cut_conservation_step():
    r = run_model(0.05, 0.3, DRIFT, geometry=GEO["step"])
    xq, wq = np.polynomial.legendre.leggauss(64)
    y = 0.1 * (1 + xq)
    m = moments(np.column_stack([np.full_like(y, 0.3), y]), r)
    through = 0.1 * wq @ m["nu"][:, 0]                 # rightward through x = 0.3, 0 < y < 0.2
    p = r["panels"]
    right = (p["label"] == "pump") & (p["p0"][:, 0] >= 0.3 - 1e-12)
    pumped_right = (r["zeta"][right] * r["arriving"][right]).sum()
    assert through == pytest.approx(r["leaving"]["gate1"] - r["inflow"]["gate1"] + pumped_right, rel=1e-4)


def test_points_outside_gas_raise():
    r = run_model(0.05, geometry=GEO["step"])
    with pytest.raises(ValueError, match="outside the gas"):
        moments(np.array([[0.1, 0.1], [0.3, 0.3]]), r)


def test_reflex_corner_is_limit_from_inside():
    # the nudge goes along the bisector (-1, -1)/sqrt(2); the limit depends on the direction
    r = run_model(0.02, 0.3, DRIFT, geometry=GEO["step"])
    a = moments(np.array([[0.2, 0.2]]), r)
    b = moments(np.array([[0.2 - 1e-7, 0.2 - 1e-7]]), r)
    for key in ("n", "T", "p"):
        assert a[key] == pytest.approx(b[key], rel=1e-5), key
    assert np.allclose(a["u"], b["u"], rtol=1e-5, atol=1e-3)


def test_cell_average_step_nan_outside():
    c = cell_average(run_model(0.05, 0.3, geometry=GEO["step"]), 4, 4)
    ix, iy = np.meshgrid(np.arange(4), np.arange(4))
    out = ((ix >= 2) & (iy >= 2)).ravel()              # x > 0.2 and y > 0.2
    for key in ("n", "u", "T", "p"):
        v = c[key].reshape(16, -1)
        assert np.all(np.isnan(v[out])), key
        assert np.all(np.isfinite(v[~out])), key


def test_moments_memory_bounded(monkeypatch):
    # final review: all points' pieces at once grew as points x panels (0.9 GB on the box
    # at mesh 0.005); _sums now takes the points in chunks of at most MAX_PIECES pieces
    import radiosity.moments as mom
    r = run_model(0.05, 0.3, DRIFT)
    pts = np.random.default_rng(1).uniform(0.01, 0.49, (500, 2))
    whole = mom._sums(pts, r, 64)
    sizes, real = [], mom.visible_pieces

    def spy(x, panels, **kw):
        sizes.append(len(x) * len(panels["p0"]))
        return real(x, panels, **kw)
    monkeypatch.setattr(mom, "visible_pieces", spy)
    monkeypatch.setattr(mom, "MAX_PIECES", 4000)          # 100 points of 40 panels
    parts = mom._sums(pts, r, 64)
    assert len(sizes) == 5 and max(sizes) <= 4000
    for a, b in zip(whole, parts):
        assert np.array_equal(a, b)


# Gas re-emitted by partly absorbing gates

def test_reflecting_gates_uniform_equilibrium():
    # no pump, gates alpha = 0.5 at rest at T_wall with n_in: uniform n = n_in / alpha
    g = {"n": 1e19, "T": 300.0, "V": np.zeros(3)}
    r = run_model(0.02, 0.0, {"gate1": [g], "gate2": [dict(g)]}, T_wall=300.0,
                  absorbance={"gate1": 0.5, "gate2": 0.5})
    m = moments(INSIDE, r)
    assert np.allclose(m["n"], 2e19, rtol=1e-6, atol=0)
    assert np.allclose(m["T"], 300.0, rtol=1e-8, atol=0)
    assert np.allclose(m["u"], 0.0, atol=1e-6 * np.sqrt(K_B * 300 / M_D2))


def test_mixed_absorbance_moments_finite():
    r = run_model(0.05, 0.3, absorbance={"gate1": 1.0, "gate2": 0.3})
    mesh = moments_on_mesh(r)
    for k in ("n", "T", "p"):
        assert np.all(np.isfinite(mesh[k]))
