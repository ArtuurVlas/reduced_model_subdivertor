"""The solver against chosen exact solutions (collisions/manufactured.py): errors must fall with the square of the mesh size. Full study: docs/research/2026-12-26-constructed-solutions.md"""
import shutil

import numpy as np
import pytest

if shutil.which("gcc") is None:
    pytest.skip("needs gcc", allow_module_level=True)
from collisions import dvm, groups, manufactured as mm
from collisions.gas import rate_d2
from radiosity.mesh import build_mesh

MODELS = {"BGK": {}, "Shakhov": {"prandtl": 2 / 3}, "ES-BGK": {"prandtl": 2 / 3, "es": True}}
FIELDS = ("n", "ux", "uy", "T")


@pytest.fixture(scope="module")
def meshes():
    P, X, t, _ = build_mesh(mm.square(), 0.25)
    return [dvm.Mesh(X, t, P, 8) for X, t, P in (mm.refine(X, t, P, k) for k in range(3))]


def study(meshes, chosen, Kn, **kw):
    return [mm.errors(mm.solve(chosen, m, Kn, 1.0, accelerate=True, tol=1e-7, S=12, **kw), chosen, 1e19, 300.0) for m in meshes]


@pytest.mark.parametrize("model", MODELS)
@pytest.mark.parametrize("Kn", [10, 1, 0.1])
def test_second_order_in_all_fields(meshes, model, Kn):
    a, b = study(meshes[1:], mm.two_streams(1.0), Kn, **MODELS[model])
    for k in FIELDS:
        assert b[k][0] < 6e-4 and np.log2(a[k][0] / b[k][0]) > 1.85, k
        assert b[k][1] < 3e-3
    for k in ("Pxx", "Pxy", "Pyy", "Qx", "Qy"):
        assert b[k][0] < 3e-4 and np.log2(a[k][0] / b[k][0]) > 1.6, k


def test_dense_gas_converges(meshes):
    a, b = study(meshes[1:], mm.two_streams(1.0), 0.01, prandtl=2 / 3, es=True)
    for k in FIELDS:
        assert b[k][0] < 1.5e-3 and a[k][0] / b[k][0] > 2.3


def test_the_test_notices_a_wrong_collision_rate(meshes):
    """1 % more collisions in the solver than in the source: the error stops falling."""
    f = mm.two_streams(1.0)
    wrong = lambda x, y, n0, T0, rate: mm.relaxation(f)(x, y, n0, T0, rate / 1.01)
    right, off = study(meshes[2:], f, 0.1)[0], study(meshes[2:], f, 0.1, collisions=wrong)[0]
    assert off["Pxy"][0] > 5 * right["Pxy"][0]


def test_walls_send_back_what_they_should(meshes):
    a, b = study(meshes[1:], mm.two_streams(1.0), 1, walls=("bottom", "right", "left"))
    for k in FIELDS:
        assert b[k][0] < 5e-3 and a[k][0] / b[k][0] > 1.5


def test_rate_that_depends_on_temperature(meshes):
    f, n0 = mm.two_streams(1.0), 1.0 * np.sqrt(2 * dvm.K_B * 300 / dvm.M_D2) / rate_d2(300.0)
    e = [mm.errors(dvm.solve(None, None, {"scale": {"n": n0, "T": 300.0}}, mesh=m, D=8, S=12, T_max=750.0, rate=rate_d2, tol=1e-7,
                             imposed=mm.imposed(f, mm.relaxation(f))), f, n0, 300.0) for m in meshes[1:]]
    for k in FIELDS:
        assert np.log2(e[0][k][0] / e[1][k][0]) > 1.85


def test_groups_second_order(meshes):
    p, limits = np.pi, np.array([2.5])
    f = [mm.Mixture(lambda x, y: (1 + 0.5 * np.sin(p * x) * np.cos(p * y), 0.3 + 0.2 * y, 0.2 - 0.3 * x, 1 + 0.3 * x)),
         mm.Mixture(lambda x, y: (0.2 + 0.1 * np.cos(p * (x - y)), 0.8 + 0 * x, -0.4 + 0.5 * x, 6 - 1.5 * y))]
    n0 = np.sqrt(2 * dvm.K_B * 300 / dvm.M_D2) / rate_d2(300.0)
    e = []
    for m in meshes[:2]:
        s = mm.solve_groups(f, mm.group_terms(f, limits), m, limits, n0, S=12, S_hot=20, tol=1e-5, rate=rate_d2)
        n = [(g.moments(*np.moveaxis(np.einsum("qi,kix->kqx", mm.POINTS, m.xy[m.tri]), -1, 0))[0]) @ mm.WEIGHTS for g in f]
        e.append([np.sqrt(np.average((s["state"][0][k] / n0 / n[k] - 1)**2, weights=m.area)) for k in range(2)])
    assert e[1][0] < 1e-3 and e[1][1] < 3e-3 and min(np.log2(np.array(e[0]) / e[1])) > 1.7


def hot_beam(mesh, Kn, monkeypatch):
    """Hot beam that dies out in cold gas (case hot of docs/research/reference_checks/manufactured_boltzmann.py) with the terms of the groups model as source: the source is negative in places."""
    beam = lambda x, y: 0.1 * np.exp(-x / (0.9 * Kn)) * 0.15 / (0.15 + 0.4 * x) * np.exp(-((y - 0.5) / (0.15 + 0.4 * x))**2)
    chosen, limits, n0 = [mm.Fixed(lambda x, y: (1 + 0.3 * x,), (0.0, 0.0, 1.0)), mm.Fixed(lambda x, y: (beam(x, y),), (1.8, 0.0, 8.0))], np.array([2.8]), 1e19
    K = 2 * np.sqrt(2 * dvm.K_B * 300 / dvm.M_D2) / (Kn * n0)
    monkeypatch.setattr(groups, "pair_rate", lambda T, slip: np.full(np.shape(T), K))
    monkeypatch.setattr(groups, "self_rate", lambda T: np.full(np.shape(T), K / 2))
    return mm.solve_groups(chosen, mm.group_terms(chosen, limits), mesh, limits, n0, S=28, S_hot=28, tol=1e-6, rate=K / 2)


def test_every_group_closes_with_an_imposed_source(meshes, monkeypatch):
    s = hot_beam(meshes[1], 0.4, monkeypatch)
    assert np.abs(s["group_balance"]).max() < 1e-6 and s["cut_off"].max() < 1e-6 and s["rounds"] < 15


def test_a_steady_state_that_is_no_solution_is_refused(monkeypatch):
    """From a cold start the hot group stays empty here, just as steady as the right answer. Without the balance per group it was returned as converged."""
    P, X, t, _ = build_mesh(mm.square(), 0.25)
    X, t, P = mm.refine(X, t, P)
    mesh = dvm.Mesh(X, t, P, 16)
    with pytest.raises(RuntimeError, match="not a solution .*group 1 of 2"):
        hot_beam(mesh, 0.2, monkeypatch)
    monkeypatch.setattr(groups, "GAP", np.inf)
    with pytest.warns(UserWarning, match="group 1 of 2 came out negative"):
        s = hot_beam(mesh, 0.2, monkeypatch)
    assert np.abs(s["group_balance"]).max() > 0.02 and s["cut_off"].max() > 0.5 and s["history"][-1] < 1e-6


# the exact collision integral

def velocities(D=24, S=40, top=9.0):
    x, w = np.polynomial.legendre.leggauss(S)
    c, phi = top * (x + 1) / 2, (np.arange(D) + 0.5) * 2 * np.pi / D
    return np.outer(np.cos(phi), c), np.outer(np.sin(phi), c), w * top / 2 * c * 2 / D


def test_exact_gain_keeps_a_maxwellian_and_mixes_two_at_rest():
    X, Y, _ = velocities()
    g, h = mm.gain((0.3, 0.1, 1.0), (0.3, 0.1, 1.0), X, Y)
    M = np.exp(-(X - 0.3)**2 - (Y - 0.1)**2)
    assert np.abs(g - M).max() < 1e-12 and np.abs(h - M / 2).max() < 1e-12
    s, w = np.polynomial.legendre.leggauss(30)
    T = 1 + 1.5 * (s + 1) / 2                               # every temperature in between is equally likely
    g, h = mm.gain((0.0, 0.0, 1.0), (0.0, 0.0, 2.5), X, Y)
    known = np.exp(-(X**2 + Y**2)[..., None] / T) / T @ (w / 2)
    assert np.abs(g - known).max() < 1e-12


def test_exact_gain_keeps_number_momentum_and_energy_and_groups_exchange_agrees():
    """With all products in one group, the rule of groups.exchange must give the moments of the exact gain: its formulas are exact up to third moments."""
    a, b = (0.6, -0.2, 1.0), (-0.3, 0.3, 1.8)
    X, Y, w = velocities()
    g, h = mm.gain(a, b, X, Y)
    m = [(w * q).sum() for q in (g, g * X, g * Y, g * X * X, g * X * Y, g * Y * Y, h, g * X * (X**2 + Y**2) + h * X, g * Y * (X**2 + Y**2) + h * Y)]
    np.testing.assert_allclose(m[:3], [1, 0.15, 0.05], atol=1e-9)
    unit = np.sqrt(2 * dvm.K_B * 300 / dvm.M_D2)
    old = groups.pair_rate, groups.self_rate
    try:
        groups.pair_rate, groups.self_rate = (lambda T, slip: np.full(np.shape(T), 0.5)), (lambda T: np.zeros(np.shape(T)))
        n, u, T = np.ones((2, 1)), np.array([a[:2], b[:2]])[:, None] * unit, np.array([[a[2]], [b[2]]]) * 300
        _, num, mom, sec, third = groups.exchange(n, u, T, np.array([1e-3]))         # everything is hotter than that: group 1
    finally:
        groups.pair_rate, groups.self_rate = old
    np.testing.assert_allclose([num[1, 0], *mom[1, 0] / unit, *sec[1, 0] / unit**2, *third[1, 0] / unit**3], m, rtol=1e-6)


def test_exact_collision_term_of_bkw_equals_that_of_maxwellians():
    """BKW as a combination of five Maxwellians at rest (derivative to the temperature by fourth-order differences)"""
    K, T, d = 0.8, 1.3, 0.02
    t, a, b = T * K, (5 * K - 3) / (2 * K), (1 - K) / (K**2 * T)
    parts = [(b * t * k / (12 * d), t * z) for k, z in ((1, 1 - 2 * d), (-8, 1 - d), (8, 1 + d), (-1, 1 + 2 * d))] + [(a + 1.5 * b * t, t)]
    one, two = mm.Fixed(lambda x, y: [p[0] + 0 * x for p in parts], *[(0.0, 0.0, p[1]) for p in parts]), mm.BKW(lambda x, y: (1 + 0 * x, 0 * x, 0 * x, T + 0 * x, K + 0 * x))
    z, c = np.zeros(1), np.linspace(0.1, 5, 30)
    for u, v in zip(*(f.boltzmann(z, z, 1e19, 300.0, 1e-16)(0.6, 0.8, c, 0.0) for f in (one, two))):
        assert np.abs(u - v).max() < 1e-4 * np.abs(v).max()


def test_exact_products_per_group_have_the_moments_of_groups_exchange():
    """Hot beam in cold gas, Maxwell molecules: every group must gain the number, momentum and energy that the model gives it, and the groups together the exact collision term."""
    K, limits, both = 1e-16, np.array([2.8]), mm.Fixed(lambda x, y: (1 + 0 * x, 0.1 + 0 * x), (0.0, 0.0, 1.0), (1.8, 0.0, 8.0))
    chosen = [mm.Fixed(lambda x, y, i=i: (both.densities(x, y)[i],), p) for i, p in enumerate(both.same)]
    c, q, ref = dvm.speeds(40, 14.0)
    angle, z = (np.arange(48) + 0.5) * 2 * np.pi / 48, np.zeros(1)

    def moments(collide):
        out = 0
        for ex, ey in zip(np.cos(angle), np.sin(angle)):
            g, h = (F[0] * q for F in collide(ex, ey, c, ref))
            out = out + np.array([g.sum(), (g * c).sum() * ex, (g * c**2 + h).sum()])
        return out
    old = groups.pair_rate, groups.self_rate
    try:
        groups.pair_rate, groups.self_rate = (lambda T, slip: np.full(np.shape(T), K)), (lambda T: np.full(np.shape(T), K / 2))
        exact, model = ([moments(t(z, z, 1e19, 300.0, K / 2)) for t in make(chosen, limits)] for make in (mm.group_boltzmann, mm.group_terms))
    finally:
        groups.pair_rate, groups.self_rate = old
    assert np.abs(model[0]).min() > 1e-3 * np.abs(model[0]).max()
    np.testing.assert_allclose(exact, model, rtol=1e-3)
    np.testing.assert_allclose(exact[0] + exact[1], 0, atol=1e-6 * np.abs(exact[0]).max())
