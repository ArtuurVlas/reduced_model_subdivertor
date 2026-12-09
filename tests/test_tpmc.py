import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import kstest

from radiosity.constants import K_B, M_D2
from montecarlo.tpmc import sample_diffuse, sample_gate_inflow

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
    from radiosity.gatesource import emission_cdf          # test only: tpmc itself stays independent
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

from radiosity.mesh import build_box_panels
from montecarlo.tpmc import run_tpmc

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


# ---- moments step, Task 4: per-cell tallies ------------------------------------------

from montecarlo.tpmc import chords

EDGES = np.linspace(0.0, 0.5, 11)


def test_chords_sum_to_flight_length():
    rng = np.random.default_rng(3)
    pos = rng.random((500, 2)) * 0.5
    end = rng.random((500, 2)) * 0.5
    pos[:50, 0] = 0.25                       # starting on a grid line
    pos[50:100, 1] = 0.0                     # starting on the boundary
    end[100:150, 0] = 0.5                    # ending on the boundary
    end[150:160] = pos[150:160] + [0.07, 0.0]   # horizontal flights
    f, c, L = chords(pos, end, EDGES, EDGES)
    assert np.all(L > 0) and np.all((c >= 0) & (c < 100))
    total = np.bincount(f, weights=L, minlength=len(pos))
    assert np.allclose(total, np.linalg.norm(end - pos, axis=1), rtol=1e-12, atol=0)


def test_chords_single_known_flight():
    f, c, L = chords(np.array([[0.01, 0.01]]), np.array([[0.12, 0.01]]), EDGES, EDGES)
    order = np.argsort(c)
    assert np.array_equal(f, [0, 0, 0])
    assert np.array_equal(c[order], [0, 1, 2])
    assert np.allclose(L[order], [0.04, 0.05, 0.02], rtol=1e-12, atol=0)


def test_cells_no_pump_uniform():
    r = run_tpmc(BOX, zeta_pump=0.0, grid=(5, 5), n_particles=100_000, seed=11)
    c = r["cells"]
    assert c["n"].shape == (25,) and c["u"].shape == (25, 3)
    assert len(c["x_edges"]) == 6 and len(c["y_edges"]) == 6
    assert np.sum(np.abs(c["n"] - 1e19) < 4 * c["n_err"]) >= 24
    assert np.sum(np.abs(c["T"] - 300.0) < 4 * c["T_err"]) >= 24
    assert np.sum(np.abs(c["p"] - 1e19 * K_B * 300.0) < 4 * c["p_err"]) >= 24


def test_cells_reproducible_and_flux_results_unchanged(mc):
    a = run_tpmc(BOX, zeta_pump=0.3, gates=DRIFT, seed=7, grid=(4, 4), **SMALL)
    b = run_tpmc(BOX, zeta_pump=0.3, gates=DRIFT, seed=7, grid=(4, 4), **SMALL)
    for key in ("n", "u", "T", "p", "n_err", "u_err", "T_err", "p_err"):
        assert np.array_equal(a["cells"][key], b["cells"][key], equal_nan=True), key
    assert a["pumped_fraction"] == mc["pumped_fraction"]
    assert np.array_equal(a["arriving"], mc["arriving"])
    assert "cells" not in mc


def test_cells_few_particles():
    r = run_tpmc(BOX, zeta_pump=0.3, grid=(10, 10), n_particles=8, n_batches=4, seed=5)
    c = r["cells"]
    assert np.all(np.isfinite(c["n"])) and np.all(c["n"] >= 0)
    empty = c["n"] == 0
    assert empty.any()
    assert np.all(np.isnan(c["u"][empty])) and np.all(np.isnan(c["T"][empty]))
    assert np.all(c["p"][empty] == 0)


# ---- wall temperature per segment ---------------------------------------------

from radiosity.walls import wall_segments

MIXED = {"pump": 77.0, "right": 450.0, "top": 300.0, "left": 300.0}


def test_diffuse_per_particle_temperature():
    rng = np.random.default_rng(3)
    T_k = np.r_[np.full(K, 100.0), np.full(K, 900.0)]
    _, v_t, _ = sample_diffuse(rng, 2 * K, T_k)
    for half, t in ((v_t[:K], 100.0), (v_t[K:], 900.0)):
        assert half.std() == pytest.approx(np.sqrt(K_B * t / M_D2), rel=0.01)


def test_tpmc_uniform_table_same_as_number():
    kw = dict(n_particles=2000, seed=1, grid=(2, 2))
    a = run_tpmc(BOX, 0.3, None, T_wall=450.0, **kw)["cells"]
    b = run_tpmc(BOX, 0.3, None, T_wall={s: 450.0 for s in wall_segments(BOX)}, **kw)["cells"]
    for key in ("n", "T", "u"):
        np.testing.assert_array_equal(a[key], b[key])


def test_tpmc_mixed_walls_finite_cells():
    c = run_tpmc(BOX, 0.3, None, n_particles=2000, seed=1, T_wall=MIXED, grid=(2, 2))["cells"]
    assert np.all(np.isfinite(c["n"])) and np.all(np.isfinite(c["T"]))


def test_tpmc_rejects_bad_T_wall():
    with pytest.raises(ValueError, match="T_wall"):
        run_tpmc(BOX, T_wall={"pump": 77.0})


# ---- arbitrary polygon geometry ---------------------------------------------------

from pathlib import Path

from montecarlo.tpmc import _first_hit
from radiosity.geometry import load_geometry
from radiosity.mesh import build_panels

ROOT = Path(__file__).resolve().parents[1]
STEP_G = load_geometry(ROOT / "geometries/step.toml")
STEP = build_panels(STEP_G, 0.05)


def test_first_hit_arc_coordinate_step():
    pos = np.array([[0.1, 0.1], [0.1, 0.35]])
    d = np.array([[1.0, 0.0], [1.0, -1.0]]) / np.array([[1.0], [np.sqrt(2)]])
    s = _first_hit(pos, d, build_panels(STEP_G, 0.1))
    # gate1 at (0.4, 0.1); the vertical step edge at (0.2, 0.25)
    assert s == pytest.approx([0.4 + 0.1, 0.4 + 0.2 + 0.2 + 0.05], abs=1e-12)


def test_every_particle_ends_step():
    r = run_tpmc(STEP, zeta_pump=0.3, gates=DRIFT, seed=7, n_particles=2000, n_batches=10)
    assert r["pumped_fraction"] + sum(r["leaving_fraction"].values()) == pytest.approx(1.0, abs=1e-12)
    assert 0 < r["pumped_fraction"] < 1


def test_no_pump_everything_leaves_step():
    r = run_tpmc(STEP, zeta_pump=0.0, seed=7, n_particles=2000, n_batches=10)
    assert r["pumped_fraction"] == 0.0
    walls = STEP["label"] == "wall"
    assert np.array_equal(r["emitted"][walls], r["arriving"][walls])


def test_cells_no_pump_uniform_step():
    c = run_tpmc(STEP, zeta_pump=0.0, grid=(4, 4), n_particles=100_000, seed=11)["cells"]
    ix, iy = np.meshgrid(np.arange(4), np.arange(4))
    out = ((ix >= 2) & (iy >= 2)).ravel()              # x > 0.2 and y > 0.2: outside the gas
    for key in ("n", "n_err", "u", "u_err", "T", "T_err", "p", "p_err"):
        v = c[key].reshape(16, -1)
        assert np.all(np.isnan(v[out])), key
        assert np.all(np.isfinite(v[~out])), key
    assert np.all(np.abs(c["n"][~out] - 1e19) < 5 * c["n_err"][~out])


# Gate absorbance: leave with probability alpha, else re-emitted at T_gate

PUMPED_SEED1, LEAVING1_SEED1 = 0.3691, 0.3158      # recorded before absorbance existed


def test_absorbance_one_same_random_stream():
    p = build_box_panels(0.05)
    r = run_tpmc(p, 0.3, n_particles=20_000, n_batches=20, seed=1,
                 absorbance={"gate1": 1, "gate2": 1})
    assert r["pumped_fraction"] == PUMPED_SEED1
    assert r["leaving_fraction"]["gate1"] == LEAVING1_SEED1


def test_reflecting_gates_everything_pumped_mc():
    r = run_tpmc(build_box_panels(0.05), 0.3, n_particles=4_000, seed=2,
                 absorbance={"gate1": 0.0, "gate2": 0.0})
    assert r["pumped_fraction"] == 1.0
    assert all(v == 0.0 for v in r["leaving_fraction"].values())


def test_no_sink_raises_mc():
    with pytest.raises(ValueError, match="no sink"):
        run_tpmc(build_box_panels(0.05), 0.0, n_particles=100,
                 absorbance={"gate1": 0.0, "gate2": 0.0})
