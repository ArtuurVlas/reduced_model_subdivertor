import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import kstest

from constants import K_B, M_D2
from tpmc import sample_diffuse, sample_gate_inflow

T = 300.0
K = 200_000
BETA = M_D2 / (2 * K_B * T)
VTH = 1 / np.sqrt(BETA)


def test_diffuse_projected_cosine_law():
    v_n, v_t, v_z = sample_diffuse(np.random.default_rng(1), K, T)
    assert v_n.shape == v_t.shape == v_z.shape == (K,)
    assert np.all(v_n > 0)
    sin_alpha = np.sin(np.arctan2(v_t, v_n))
    assert kstest(sin_alpha, "uniform", args=(-1, 2)).pvalue > 0.01


def test_diffuse_normal_mean():
    v_n, _, v_z = sample_diffuse(np.random.default_rng(1), K, T)
    se = v_n.std() / np.sqrt(K)
    assert abs(v_n.mean() - np.sqrt(np.pi / (4 * BETA))) < 4 * se
    assert abs(v_z.std() - np.sqrt(1 / (2 * BETA))) < 0.01 * np.sqrt(1 / (2 * BETA))


@pytest.mark.parametrize("s", [-2.0, 0.0, 1.0, 3.0])
def test_gate_vn_mean(s):
    U_n = s * VTH
    v_n, v_t, v_z = sample_gate_inflow(np.random.default_rng(1), K, T, U_n, 250.0, -400.0)
    assert v_n.shape == (K,) and np.all(v_n > 0)
    w = lambda v, p: v**p * np.exp(-BETA * (v - U_n) ** 2)
    vmax = max(U_n, 0) + 12 * VTH
    expected = quad(w, 0, vmax, args=(2,), epsrel=1e-12)[0] / quad(w, 0, vmax, args=(1,), epsrel=1e-12)[0]
    assert abs(v_n.mean() - expected) < 4 * v_n.std() / np.sqrt(K)
    # tangential and out-of-plane components: shifted Maxwellians
    sig = np.sqrt(1 / (2 * BETA))
    assert abs(v_t.mean() - 250.0) < 4 * sig / np.sqrt(K)
    assert abs(v_z.mean() + 400.0) < 4 * sig / np.sqrt(K)


def test_gate_angles_match_emission_law():
    from gatesource import emission_cdf          # test only: tpmc itself stays independent
    normal, tangent = np.array([0.0, -1.0]), np.array([-1.0, 0.0])
    V = np.array([600.0, -600.0, 300.0])
    U_n, U_t = V[:2] @ normal, V[:2] @ tangent
    v_n, v_t, _ = sample_gate_inflow(np.random.default_rng(1), K, T, U_n, U_t, V[2])
    alpha, H = emission_cdf([{"n": 1e19, "T": T, "V": V}], normal, tangent)
    cdf = lambda a: np.interp(a, alpha, H)
    assert kstest(np.arctan2(v_t, v_n), cdf).pvalue > 0.01


@pytest.mark.parametrize("s", [-2.0, 1.0, 3.0])
def test_gate_vn_distribution(s):
    # full shape of the sampled v_n vs the exact CDF of p(v) ∝ v exp(-beta (v - U_n)^2)
    from scipy.integrate import cumulative_trapezoid
    U_n = s * VTH
    v_n, _, _ = sample_gate_inflow(np.random.default_rng(2), K, T, U_n, 0.0, 0.0)
    v = np.linspace(0, max(U_n, 0) + 12 * VTH, 200_001)
    c = cumulative_trapezoid(v * np.exp(-BETA * (v - U_n) ** 2), v, initial=0)
    assert kstest(v_n, lambda x: np.interp(x, v, c / c[-1])).pvalue > 0.01


# ---- Task 7: transport and tallies --------------------------------------------------

from mesh import build_box_panels
from tpmc import run_tpmc

BOX = build_box_panels(0.05)
DRIFT = {"gate1": [{"n": 1e19, "T": 300.0, "V": np.array([600.0, -600.0, 300.0])}],
         "gate2": [{"n": 1e19, "T": 300.0, "V": np.array([600.0, -600.0, 300.0])}]}
SMALL = dict(n_particles=20_000, n_batches=10)


@pytest.fixture(scope="module")
def mc():
    return run_tpmc(BOX, zeta_pump=0.3, gates=DRIFT, seed=7, **SMALL)


def test_every_particle_ends(mc):
    assert mc["pumped_fraction"] + sum(mc["leaving_fraction"].values()) == pytest.approx(1.0, abs=1e-12)
    assert 0 < mc["pumped_fraction"] < 1
    assert mc["pumped_fraction_err"] > 0


def test_gate_arrivals_are_leaving(mc):
    total = sum(mc["inflow"].values())
    gates = np.char.startswith(BOX["label"].astype(str), "gate")
    assert mc["arriving"][gates].sum() == pytest.approx(sum(mc["leaving_fraction"].values()) * total,
                                                        rel=1e-12)
    for g in ("gate1", "gate2"):
        assert mc["arriving"][BOX["label"] == g].sum() == pytest.approx(mc["leaving_fraction"][g] * total,
                                                                         rel=1e-12)
    assert np.all(mc["emitted"][gates] == 0)
    assert mc["arriving"].shape == mc["arriving_err"].shape == (len(BOX["length"]),)


def test_no_pump_everything_leaves():
    r = run_tpmc(BOX, zeta_pump=0.0, seed=7, **SMALL)
    assert r["pumped_fraction"] == 0.0
    # walls re-emit everything that arrives
    walls = BOX["label"] == "wall"
    assert np.array_equal(r["emitted"][walls], r["arriving"][walls])


def test_reproducible(mc):
    again = run_tpmc(BOX, zeta_pump=0.3, gates=DRIFT, seed=7, **SMALL)
    assert np.array_equal(again["arriving"], mc["arriving"])
    assert again["pumped_fraction"] == mc["pumped_fraction"]


# ---- final review fixes ------------------------------------------------------------

def test_zero_inflow_gate():
    gates = {"gate1": DRIFT["gate1"], "gate2": [dict(DRIFT["gate1"][0], n=0.0)]}
    r = run_tpmc(BOX, zeta_pump=0.3, gates=gates, seed=7, **SMALL)
    assert r["inflow"]["gate2"] == 0.0
    assert r["pumped_fraction"] + sum(r["leaving_fraction"].values()) == pytest.approx(1.0, abs=1e-12)
    assert r["leaving_fraction"]["gate2"] > 0          # still open: gas from gate1 leaves there


def test_missing_gate_is_open_without_inflow():
    r = run_tpmc(BOX, zeta_pump=0.3, gates={"gate1": DRIFT["gate1"]}, seed=7, **SMALL)
    assert set(r["leaving_fraction"]) == {"gate1", "gate2"}
    assert r["inflow"]["gate2"] == 0.0
    assert r["leaving_fraction"]["gate2"] > 0


def test_unknown_gate_label_raises():
    with pytest.raises(ValueError, match="gate3"):
        run_tpmc(BOX, gates={"gate3": DRIFT["gate1"]}, **SMALL)
