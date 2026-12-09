import numpy as np
import pytest

from compare import compare_case, z_summary

DRIFT_V = (600.0, -600.0, 300.0)


def _gates(V):
    c = {"n": 1e19, "T": 300.0, "V": np.asarray(V, dtype=float)}
    return {"gate1": [c], "gate2": [dict(c)]}


@pytest.mark.slow
@pytest.mark.parametrize("V", [(0.0, 0.0, 0.0), DRIFT_V], ids=["rest", "drift"])
def test_deterministic_matches_tpmc(V):
    det, mc = compare_case(mesh_size=0.01, zeta_pump=0.3, gates=_gates(V),
                           n_particles=200_000, seed=12345)
    assert abs(det["pumped_fraction"] - mc["pumped_fraction"]) < 3 * mc["pumped_fraction_err"]
    for g in ("gate1", "gate2"):
        assert abs(det["leaving_fraction"][g] - mc["leaving_fraction"][g]) < 3 * mc["leaving_fraction_err"][g]
    _assert_panels_agree(det, mc)


def _assert_panels_agree(det, mc):
    # Per panel: z = (det - MC) / sigma. With sigma from 20 batch means z follows a
    # Student-t (19 dof), so over 200 panels a single |z| > 4 happens ~8% of the time by
    # chance. All panels are tallied from the same particles, so z shares one common
    # shift (at most N(0, 1)); a real model error raises the scatter around it (~1.06
    # for pure noise) or the shift beyond 3. See compare.z_summary.
    s = z_summary((det["arriving"] - mc["arriving"]) / mc["arriving_err"])
    assert abs(s["shift"]) < 3, f"shift {s['shift']:.2f}"
    assert s["scatter"] < 1.3, f"scatter {s['scatter']:.2f}"
    assert s["max_dev"] < 5, f"max |z - shift| {s['max_dev']:.2f}"


def test_compare_case_uses_same_panels():
    det, mc = compare_case(mesh_size=0.05, zeta_pump=0.3, gates=_gates((0, 0, 0)),
                           n_particles=2_000, seed=1)
    assert mc["arriving"].shape == det["arriving"].shape
    for g in ("gate1", "gate2"):
        assert mc["inflow"][g] == pytest.approx(det["inflow"][g], rel=1e-12)


def test_case_parser_T_wall():
    from show_results import case_parser
    assert case_parser().parse_args([]).T_wall == 300.0
    assert case_parser().parse_args(["--T_wall", "450"]).T_wall == 450.0


def test_compare_passes_T_wall(monkeypatch):
    import compare
    seen = {}
    real = compare.run_tpmc

    def spy(*args, **kw):
        seen.update(kw)
        return real(*args, **kw)
    monkeypatch.setattr(compare, "run_tpmc", spy)
    det, _ = compare.compare_moments(0.05, 0.3, None, 200, 1, nx=2, ny=2, T_wall=450.0)
    assert seen["T_wall"] == 450.0


# ---- arbitrary polygon geometry ---------------------------------------------------

from pathlib import Path

from radiosity.geometry import load_geometry

ROOT = Path(__file__).resolve().parents[1]
GEO = {"step": ROOT / "geometries/step.toml", "jt60sa": ROOT / "geometries/jt60sa_subdivertor.toml"}


@pytest.mark.slow
@pytest.mark.parametrize("g", ["step", "jt60sa"])
def test_fractions_match_tpmc_polygon(g):
    det, mc = compare_case(0.02, 0.3, _gates(DRIFT_V), 200_000, 1, geometry=load_geometry(GEO[g]))
    assert abs(det["pumped_fraction"] - mc["pumped_fraction"]) < 3 * mc["pumped_fraction_err"]
    for name in ("gate1", "gate2"):
        assert abs(det["leaving_fraction"][name] - mc["leaving_fraction"][name]) \
            < 3 * mc["leaving_fraction_err"][name]
    _assert_panels_agree(det, mc)


@pytest.mark.parametrize("absorbance, T_reflect, gates", [
    ({"gate1": 0.5}, None, None),                                    # mixed with gate2 = 1
    ({"gate2": 0.4}, {"gate2": 500.0},
     {"gate1": [{"n": 1e19, "T": 300.0, "V": np.zeros(3)}], "gate2": []}),   # open gate reflecting
], ids=["mixed", "open_reflecting"])
def test_det_vs_mc_with_absorbance(absorbance, T_reflect, gates):
    det, mc = compare_case(0.05, 0.3, gates, 200_000, 12345,
                           absorbance=absorbance, T_reflect=T_reflect)
    assert abs(det["pumped_fraction"] - mc["pumped_fraction"]) < 3 * mc["pumped_fraction_err"]
    for g in ("gate1", "gate2"):
        assert abs(det["leaving_fraction"][g] - mc["leaving_fraction"][g]) < 3 * mc["leaving_fraction_err"][g] + 1e-12
    _assert_panels_agree(det, mc)


def test_print_comparison_exact_fractions(capsys):
    # both gates reflect: every MC particle is pumped, so the MC fractions are exact
    # (error 0); the table must say so instead of dividing by zero
    import warnings
    from compare import print_comparison
    det, mc = compare_case(0.05, 0.3, None, 2_000, 1, absorbance={"gate1": 0, "gate2": 0})
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        print_comparison(det, mc)
    out = capsys.readouterr().out
    rows = [l for l in out.splitlines() if l.startswith(("pumped", "out gate"))]
    assert len(rows) == 3 and all(l.rstrip().endswith("exact") for l in rows)
    assert not any(w in l for l in rows for w in ("inf", "nan"))
