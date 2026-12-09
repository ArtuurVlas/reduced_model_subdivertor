import numpy as np
import pytest
from scipy.integrate import quad

from radiosity.constants import K_B, M_D2
from radiosity.gatesource import G_alpha, default_gates, emission_cdf, inflow_per_length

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
    assert H[-1] == pytest.approx(1.0, abs=1e-14)


def test_cdf_sum_of_maxwellians():
    c1 = comp((0.5 * VTH, -0.5 * VTH, 0), n=1e19, T=300.0)
    c2 = comp((-1.0 * VTH, -0.2 * VTH, 100.0), n=3e18, T=900.0)
    g1, g2 = inflow_per_length(c1, NORMAL), inflow_per_length(c2, NORMAL)
    _, H1 = emission_cdf([c1], NORMAL, TANGENT)
    _, H2 = emission_cdf([c2], NORMAL, TANGENT)
    _, H = emission_cdf([c1, c2], NORMAL, TANGENT)
    # weights are the inflows (analytic here, numerical in the code: agree to ~1e-8)
    assert np.allclose(H, (g1 * H1 + g2 * H2) / (g1 + g2), rtol=0, atol=1e-7)


def test_outward_drift_is_finite():
    c = comp((0, 3000.0, 0))           # drift pointing out of the box through the top gate
    gamma = inflow_per_length(c, NORMAL)
    assert np.isfinite(gamma) and gamma > 0
    G = G_alpha(np.linspace(-np.pi / 2, np.pi / 2, 101), c, NORMAL, TANGENT)
    assert np.all(np.isfinite(G)) and np.all(G >= 0)
    _, H = emission_cdf([c], NORMAL, TANGENT)
    assert np.all(np.isfinite(H))
    assert np.all(np.diff(H) >= 0)
    assert H[-1] == pytest.approx(1.0, abs=1e-14)


def test_default_gates():
    g = default_gates()
    assert set(g) == {"gate1", "gate2"}
    for comps in g.values():
        assert len(comps) == 1
        assert comps[0]["n"] == 1e19 and comps[0]["T"] == 300.0
        assert np.array_equal(comps[0]["V"], [0, 0, 0])


# ---- Task 4: adapted gate view factors and gate source Y -------------------------

from radiosity.gatesource import gate_arrival_rates, gate_view_factors
from radiosity.mesh import build_box_panels
from radiosity.viewfactors import view_factor_matrix

BOX = build_box_panels(0.02)
DRIFT = (600.0, -600.0, 300.0)


def _gate_frame(label):
    i = np.where(BOX["label"] == label)[0][0]
    return BOX["normal"][i], BOX["tangent"][i]


def _Ftilde(label, comps, **kw):
    n, t = _gate_frame(label)
    alpha, H = emission_cdf(comps, n, t)
    return gate_view_factors(BOX, label, alpha, H, **kw)


def _side(name):
    p0, p1 = BOX["p0"], BOX["p1"]
    x = {"left": 0.0, "right": 0.5}[name]
    return (np.abs(p0[:, 0] - x) < 1e-12) & (np.abs(p1[:, 0] - x) < 1e-12)


@pytest.mark.parametrize("label", ["gate1", "gate2"])
@pytest.mark.parametrize("V", [(0, 0, 0), DRIFT])
def test_gate_closure(label, V):
    assert _Ftilde(label, [comp(V)]).sum() == pytest.approx(1.0, abs=1e-12)


@pytest.mark.parametrize("label", ["gate1", "gate2"])
def test_rest_equals_crossed_string(label):
    F = view_factor_matrix(BOX)
    g = BOX["label"] == label
    expected = (BOX["length"][g, None] * F[g]).sum(axis=0) / BOX["length"][g].sum()
    assert np.allclose(_Ftilde(label, [comp((0, 0, 0))]), expected, rtol=0, atol=1e-6)


def test_tangential_drift_mirror():
    plus = {"gate1": [comp((500.0, 0, 0))], "gate2": [comp((500.0, 0, 0))]}
    minus = {"gate1": [comp((-500.0, 0, 0))], "gate2": [comp((-500.0, 0, 0))]}
    Yp, _ = gate_arrival_rates(BOX, plus)
    Ym, _ = gate_arrival_rates(BOX, minus)
    assert Yp[_side("right")].sum() == pytest.approx(Ym[_side("left")].sum(), rel=1e-6)
    assert Yp[_side("right")].sum() > Yp[_side("left")].sum()


def test_Y_sums_to_inflow():
    gates = {"gate1": [comp(DRIFT)], "gate2": [comp(DRIFT)]}
    Y, Gamma = gate_arrival_rates(BOX, gates)
    assert set(Gamma) == {"gate1", "gate2"}
    assert Gamma["gate1"] == pytest.approx(0.15 * inflow_per_length(comp(DRIFT), _gate_frame("gate1")[0]),
                                           rel=1e-12)
    assert Y.sum() == pytest.approx(Gamma["gate1"] + Gamma["gate2"], rel=1e-12)


def test_strong_drift_closure():
    V = (3 * VTH, -3 * VTH, 0)
    for label in ("gate1", "gate2"):
        assert _Ftilde(label, [comp(V)]).sum() == pytest.approx(1.0, abs=1e-12)


def test_zero_gate_contributes_nothing():
    c1 = [comp(DRIFT)]
    Y, Gamma = gate_arrival_rates(BOX, {"gate1": c1, "gate2": [comp(DRIFT, n=0.0)]})
    Y1, _ = gate_arrival_rates(BOX, {"gate1": c1})
    assert Gamma["gate2"] == 0.0
    assert np.all(np.isfinite(Y))
    assert np.allclose(Y, Y1, rtol=1e-14, atol=0)


# ---- polygons: gate factors over visible pieces ---------------------------------

from pathlib import Path

from radiosity.geometry import load_geometry
from radiosity.mesh import build_panels

ROOT = Path(__file__).resolve().parent.parent
POLY = {name: build_panels(load_geometry(ROOT / f"geometries/{f}.toml"), 0.05)
        for name, f in (("step", "step"), ("jt60sa", "jt60sa_subdivertor"))}


def _Ftilde_on(panels, label, comps, **kw):
    i = np.where(panels["label"] == label)[0][0]
    alpha, H = emission_cdf(comps, panels["normal"][i], panels["tangent"][i])
    return gate_view_factors(panels, label, alpha, H, **kw)


@pytest.mark.parametrize("shape", ["step", "jt60sa"])
@pytest.mark.parametrize("label", ["gate1", "gate2"])
@pytest.mark.parametrize("V", [(0, 0, 0), DRIFT])
def test_gate_factors_sum_to_one(shape, label, V):
    assert _Ftilde_on(POLY[shape], label, [comp(V)]).sum() == pytest.approx(1.0, abs=1e-12)


def test_gate_at_rest_matches_view_factor():
    p = POLY["step"]
    Ft = _Ftilde_on(p, "gate2", [comp((0, 0, 0))], n_gauss=64)
    assert Ft[p["segment"] == "pump"].sum() == pytest.approx(0.325140769936442, rel=1e-3)
    assert Ft[p["segment"] == "gate1"].sum() == pytest.approx(0.0, abs=1e-12)   # hidden behind r


# T_gate of a partly absorbing gate

from radiosity.gatesource import complete_absorbance, complete_gates, gate_temperatures
from radiosity.mesh import build_box_panels


def test_gate_T_is_inflow_weighted():
    p = build_box_panels(0.05)
    n_g = p["normal"][p["label"] == "gate1"][0]
    c1 = {"n": 1e19, "T": 300.0, "V": 500.0 * np.append(n_g, 0)}     # drifting inward
    c2 = {"n": 1e19, "T": 900.0, "V": -500.0 * np.append(n_g, 0)}    # drifting outward
    gates = complete_gates(p, {"gate1": [c1, c2]})
    a = complete_absorbance(p, {"gate1": 0.5}, 0.3)
    T = gate_temperatures(p, gates, a)
    g1, g2 = inflow_per_length(c1, n_g), inflow_per_length(c2, n_g)
    assert T["gate1"] == pytest.approx((g1 * 300 + g2 * 900) / (g1 + g2), rel=1e-12)
    assert T["gate1"] < 600.0          # n-weighting would give 600
    assert np.isnan(T["gate2"])


def test_gate_T_reflect_overrides_and_is_required():
    p = build_box_panels(0.05)
    gates = complete_gates(p, {"gate1": [{"n": 1e19, "T": 300.0, "V": np.zeros(3)}]})
    a = complete_absorbance(p, {"gate1": 0.5, "gate2": 0.5}, 0.3)
    with pytest.raises(ValueError, match="gate2.*T_reflect"):
        gate_temperatures(p, gates, a)
    T = gate_temperatures(p, gates, a, {"gate1": 700.0, "gate2": 400.0})
    assert T == {"gate1": 700.0, "gate2": 400.0}
    with pytest.raises(ValueError):
        gate_temperatures(p, gates, a, {"gate2": -1.0})
