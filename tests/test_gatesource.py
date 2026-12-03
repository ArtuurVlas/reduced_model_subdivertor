import numpy as np
import pytest
from scipy.integrate import quad

from constants import K_B, M_D2
from gatesource import G_alpha, default_gates, emission_cdf, inflow_per_length

# Top-gate frame: inward normal points down, tangent runs counter-clockwise (to -x)
NORMAL = np.array([0.0, -1.0])
TANGENT = np.array([-1.0, 0.0])
T = 300.0
N_DENS = 1e19
BETA = M_D2 / (2 * K_B * T)
VTH = 1 / np.sqrt(BETA)
VBAR = np.sqrt(8 * K_B * T / (np.pi * M_D2))


def comp(V, n=N_DENS, T=T):
    return {"n": n, "T": T, "V": np.asarray(V, dtype=float)}


def G_bruteforce(alpha, c):
    """int_0^inf w^2 g(w e) dw with the in-plane Maxwellian g (direct quadrature)."""
    beta = M_D2 / (2 * K_B * c["T"])
    U = c["V"][:2]
    e = np.cos(alpha) * NORMAL + np.sin(alpha) * TANGENT
    g = lambda w: w**2 * c["n"] * beta / np.pi * np.exp(-beta * np.sum((w * e - U) ** 2))
    wmax = max(U @ e, 0.0) + 12 / np.sqrt(beta)
    return quad(g, 0, wmax, epsabs=0, epsrel=1e-12, limit=200)[0]


ALPHAS = np.linspace(-1.5, 1.5, 7)


@pytest.mark.parametrize("V", [(0.7 * VTH, -1.3 * VTH, 0), (2 * VTH, 0.5 * VTH, 0)])
def test_G_matches_bruteforce(V):
    c = comp(V)
    G = G_alpha(ALPHAS, c, NORMAL, TANGENT)
    ref = np.array([G_bruteforce(a, c) for a in ALPHAS])
    assert np.allclose(G, ref, rtol=1e-8, atol=0)


@pytest.mark.parametrize("V", [(0, -1.3 * VTH, 0), (0, 0.8 * VTH, 0), (0.9 * VTH, 0, 0)])
def test_gamma_matches_angular_integral(V):
    c = comp(V)
    f = lambda a: np.cos(a) * G_alpha(np.array([a]), c, NORMAL, TANGENT)[0]
    ref = quad(f, -np.pi / 2, np.pi / 2, epsabs=0, epsrel=1e-12, limit=200)[0]
    assert inflow_per_length(c, NORMAL) == pytest.approx(ref, rel=1e-8)


def test_rest_is_cosine_law():
    c = comp((0, 0, 0))
    G = G_alpha(ALPHAS, c, NORMAL, TANGENT)
    assert np.allclose(G, G[0], rtol=1e-14, atol=0)
    assert inflow_per_length(c, NORMAL) == pytest.approx(N_DENS * VBAR / 4, rel=1e-12)


def test_Vz_does_not_matter():
    a, b = 0.4 * VTH, -0.6 * VTH
    c0, c1 = comp((a, b, 0.0)), comp((a, b, 3000.0))
    assert np.array_equal(G_alpha(ALPHAS, c0, NORMAL, TANGENT), G_alpha(ALPHAS, c1, NORMAL, TANGENT))
    assert inflow_per_length(c0, NORMAL) == inflow_per_length(c1, NORMAL)


def test_cdf_rest_matches_sine_law():
    alpha, H = emission_cdf([comp((0, 0, 0))], NORMAL, TANGENT)
    assert alpha[0] == pytest.approx(-np.pi / 2) and alpha[-1] == pytest.approx(np.pi / 2)
    assert np.allclose(H, (1 + np.sin(alpha)) / 2, rtol=0, atol=1e-6)
    assert H[0] == 0.0
    assert H[-1] == pytest.approx(1.0, abs=1e-6)


def test_cdf_sum_of_maxwellians():
    c1 = comp((0.5 * VTH, -0.5 * VTH, 0), n=1e19, T=300.0)
    c2 = comp((-1.0 * VTH, -0.2 * VTH, 100.0), n=3e18, T=900.0)
    g1, g2 = inflow_per_length(c1, NORMAL), inflow_per_length(c2, NORMAL)
    _, H1 = emission_cdf([c1], NORMAL, TANGENT)
    _, H2 = emission_cdf([c2], NORMAL, TANGENT)
    _, H = emission_cdf([c1, c2], NORMAL, TANGENT)
    assert np.allclose(H, (g1 * H1 + g2 * H2) / (g1 + g2), rtol=0, atol=1e-9)


def test_outward_drift_is_finite():
    c = comp((0, 3000.0, 0))           # drift pointing out of the box through the top gate
    gamma = inflow_per_length(c, NORMAL)
    assert np.isfinite(gamma) and gamma > 0
    G = G_alpha(np.linspace(-np.pi / 2, np.pi / 2, 101), c, NORMAL, TANGENT)
    assert np.all(np.isfinite(G)) and np.all(G >= 0)
    _, H = emission_cdf([c], NORMAL, TANGENT)
    assert np.all(np.isfinite(H))
    assert np.all(np.diff(H) >= 0)
    assert H[-1] == pytest.approx(1.0, abs=1e-6)


def test_default_gates():
    g = default_gates()
    assert set(g) == {"gate1", "gate2"}
    for comps in g.values():
        assert len(comps) == 1
        assert comps[0]["n"] == 1e19 and comps[0]["T"] == 300.0
        assert np.array_equal(comps[0]["V"], [0, 0, 0])
