import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")    # no windows in tests
import matplotlib.pyplot as plt
import numpy as np
import pytest

import run
import show_moments
from radiosity.gatesource import default_gates
from radiosity.moments import moments_on_mesh
from radiosity.solver import run_model
from run import SWITCHES, load_case, run_case

ROOT = Path(__file__).resolve().parent.parent
REFERENCE = ROOT / "tests" / "case_reference.toml"   # frozen; case.toml is the user's to edit
BASE = REFERENCE.read_text(encoding="utf-8")


def _edit(text, *pairs):
    """Replace each (old, new) in text; old must occur, so a test cannot silently edit nothing."""
    for old, new in pairs:
        assert old in text, f"{old!r} not in case text"
        text = text.replace(old, new)
    return text


def _set_gate(text, gate, body):
    """Replace everything in section [gate] (up to the next section) by body."""
    new, k = re.subn(rf"\[{gate}\][^\n]*\n.*?(?=\n\[)", f"[{gate}]\n{body}\n", text, flags=re.S)
    assert k == 1
    return new


def _write(tmp_path, text):
    path = tmp_path / "case.toml"
    path.write_text(text, encoding="utf-8")
    return path


def _load(tmp_path, *pairs):
    return load_case(_write(tmp_path, _edit(BASE, *pairs)))


def _fails(tmp_path, match, *pairs):
    with pytest.raises(ValueError, match=match):
        _load(tmp_path, *pairs)


def test_project_case_loads():
    assert load_case(ROOT / "case.toml")["path"] == ROOT / "case.toml"


def test_reference_case_loads():
    c = load_case(REFERENCE)
    assert (c["mesh_size"], c["zeta"], c["T_wall"]) == (0.01, 0.3, 300.0)
    assert (c["particles"], c["seed"], c["grid"]) == (200000, 12345, 10)
    assert c["run"] == {"mesh": 0, "results": 1, "moments": 1, "compare": 0,
                        "compare_moments": 0, "save": 0}
    ref = default_gates()
    assert set(c["gates"]) == set(ref)
    for g in ref:
        assert len(c["gates"][g]) == len(ref[g])
        for comp, r in zip(c["gates"][g], ref[g]):
            assert comp["n"] == r["n"] and comp["T"] == r["T"]
            assert isinstance(comp["V"], np.ndarray) and np.array_equal(comp["V"], r["V"])


def test_missing_key(tmp_path):
    _fails(tmp_path, r"model\.zeta", ("zeta = 0.3", ""))


def test_unknown_key(tmp_path):
    _fails(tmp_path, r"model\.zetta", ("zeta =", "zetta ="))


def test_unknown_section(tmp_path):
    _fails(tmp_path, "gate3", ("[montecarlo]", "[gate3]\nmaxwellians = []\n\n[montecarlo]"))


@pytest.mark.parametrize("value", ["2", "true", "1.0"])
def test_switch_must_be_0_or_1(tmp_path, value):
    _fails(tmp_path, r"run\.results", ("results = 1", f"results = {value}"))


@pytest.mark.parametrize("pair, key", [
    (("zeta = 0.3", 'zeta = "0.3"'), r"model\.zeta"),
    (("particles = 200000", "particles = 2e5"), r"montecarlo\.particles"),
    (("seed = 12345", "seed = true"), r"montecarlo\.seed"),
    (("T_wall = 300.0", "T_wall = false"), r"model\.T_wall"),
], ids=["string", "float-for-int", "bool-for-int", "bool-for-float"])
def test_wrong_types(tmp_path, pair, key):
    _fails(tmp_path, key, pair)


def test_V_needs_three_numbers(tmp_path):
    text = _set_gate(BASE, "gate1", "maxwellians = [ { n = 1e19, T = 300.0, V = [0.0, 0.0] } ]")
    with pytest.raises(ValueError, match=r"gate1.*V"):
        load_case(_write(tmp_path, text))


@pytest.mark.parametrize("pair, key", [
    (("mesh_size = 0.01", "mesh_size = 0"), r"model\.mesh_size"),
    (("zeta = 0.3", "zeta = 1.5"), r"model\.zeta"),
    (("T_wall = 300.0", "T_wall = -1.0"), r"model\.T_wall"),
    (("particles = 200000", "particles = 0"), r"montecarlo\.particles"),
    (("particles = 200000", "particles = 19"), r"montecarlo\.particles.*20 batches"),
    (("grid = 10", "grid = 0"), r"montecarlo\.grid"),
], ids=["mesh_size", "zeta", "T_wall", "particles", "particles-below-20", "grid"])
def test_ranges(tmp_path, pair, key):
    _fails(tmp_path, key, pair)


@pytest.mark.parametrize("body, key", [
    ("maxwellians = [ { n = -1.0, T = 300.0, V = [0.0, 0.0, 0.0] } ]", "n"),
    ("maxwellians = [ { n = 1e19, T = 0.0, V = [0.0, 0.0, 0.0] } ]", "T"),
], ids=["n", "T"])
def test_maxwellian_ranges(tmp_path, body, key):
    with pytest.raises(ValueError, match=rf"gate1.*{key}"):
        load_case(_write(tmp_path, _set_gate(BASE, "gate1", body)))


def test_ints_accepted_as_floats(tmp_path):
    text = _set_gate(_edit(BASE, ("mesh_size = 0.01", "mesh_size = 1")), "gate1",
                     "maxwellians = [ { n = 1e19, T = 300, V = [0, 0, 0] } ]")
    c = load_case(_write(tmp_path, text))
    comp = c["gates"]["gate1"][0]
    assert isinstance(c["mesh_size"], float) and c["mesh_size"] == 1.0
    assert isinstance(comp["T"], float) and comp["T"] == 300.0
    assert comp["V"].dtype == float and np.array_equal(comp["V"], [0.0, 0.0, 0.0])


def test_two_maxwellians_and_empty_gate(tmp_path):
    text = _set_gate(BASE, "gate1", "maxwellians = [\n"
                     "  { n = 1e19, T = 300.0, V = [0.0, 0.0, 0.0] },\n"
                     "  { n = 5e18, T = 2000.0, V = [0.0, -1e4, 0.0] },\n]")
    text = _set_gate(text, "gate2", "maxwellians = []")
    c = load_case(_write(tmp_path, text))
    assert len(c["gates"]["gate1"]) == 2
    second = c["gates"]["gate1"][1]
    assert second["n"] == 5e18 and second["T"] == 2000.0
    assert np.array_equal(second["V"], [0.0, -1e4, 0.0])
    assert c["gates"]["gate2"] == []


@pytest.mark.parametrize("body, key", [
    ("maxwellians = [ { n = 1e19, T = 300.0, V = [0.0, 0.0, 0.0], m = 1 } ]", "m"),
    ("maxwellians = [ { n = 1e19, V = [0.0, 0.0, 0.0] } ]", "T"),
], ids=["extra-key", "missing-T"])
def test_maxwellian_keys_strict(tmp_path, body, key):
    with pytest.raises(ValueError, match=rf"gate1.*\b{key}\b"):
        load_case(_write(tmp_path, _set_gate(BASE, "gate1", body)))


@pytest.mark.parametrize("body", [
    "maxwellians = []",
    "maxwellians = [ { n = 0.0, T = 300.0, V = [0.0, 0.0, 0.0] } ]",
], ids=["empty", "zero-density"])
def test_no_inflow(tmp_path, body):
    text = _set_gate(_set_gate(BASE, "gate1", body), "gate2", body)
    with pytest.raises(ValueError, match="no inflow"):
        load_case(_write(tmp_path, text))


# ---- run_case ---------------------------------------------------------------

@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


def _case_file(tmp_path, on=(), text=None, edits=()):
    """Case file from BASE (or text) at mesh size 0.05, with the (old, new) edits and only
    the switches in `on` set to 1."""
    text = _edit(BASE if text is None else text, ("mesh_size = 0.01", "mesh_size = 0.05"), *edits)
    for s in SWITCHES:
        text, k = re.subn(rf"^{s} = [01]", f"{s} = {int(s in on)}", text, flags=re.M)
        assert k == 1
    return _write(tmp_path, text)


def _case(tmp_path, on=(), text=None, edits=()):
    return load_case(_case_file(tmp_path, on, text, edits))


def _forbid(monkeypatch, *names):
    """Make run.<name> raise, to prove run_case does not call it."""
    def boom(*a, **k):
        raise AssertionError("must not be called")
    for name in names:
        monkeypatch.setattr(run, name, boom)


def _count(monkeypatch, name):
    """Wrap run.<name>; returns the list of keyword-argument dicts of its calls."""
    calls, orig = [], getattr(run, name)

    def wrapped(*a, **k):
        calls.append(k)
        return orig(*a, **k)
    monkeypatch.setattr(run, name, wrapped)
    return calls


def test_all_off_computes_nothing(tmp_path, monkeypatch):
    case = _case(tmp_path)
    _forbid(monkeypatch, "run_model", "build_mesh", "run_tpmc")
    assert run_case(case) == {"figures": {}}


def test_results_and_moments(tmp_path, capsys):
    case = _case(tmp_path, ("results", "moments"))
    out = run_case(case)
    assert list(out["figures"]) == ["results", "moments"]
    text = capsys.readouterr().out
    assert "pumped" in text and "probe (0.25, 0.25)" in text and "zeta 0.3" in text
    ref = run_model(0.05, 0.3, case["gates"])
    assert out["det"]["pumped_fraction"] == pytest.approx(ref["pumped_fraction"], rel=1e-12)


def test_T_wall_passed_through(tmp_path):
    case = _case(tmp_path, ("moments",), edits=[("T_wall = 300.0", "T_wall = 600.0")])
    out = run_case(case)
    np.testing.assert_allclose(out["moments"]["T"], moments_on_mesh(out["det"])["T"], rtol=1e-12)
    assert out["det"]["T_wall"] == {s: 600.0 for s in ("pump", "right", "top", "left")}


def test_moments_figure_centred_on_T_wall(tmp_path):
    from matplotlib.colors import TwoSlopeNorm
    case = _case(tmp_path, ("moments",), edits=[("T_wall = 300.0", "T_wall = 600.0")])
    out = run_case(case)
    norms = [c.norm for ax in out["figures"]["moments"].axes for c in ax.collections
             if isinstance(c.norm, TwoSlopeNorm)]
    assert norms and all(nm.vcenter == pytest.approx(600.0, rel=1e-12) for nm in norms)
    assert not hasattr(show_moments, "T_WALL")


def test_model_runs_once(tmp_path, monkeypatch):
    case = _case(tmp_path, ("results", "moments", "compare", "compare_moments"),
                 edits=[("particles = 200000", "particles = 2000"), ("grid = 10", "grid = 4")])
    calls = _count(monkeypatch, "run_model")
    run_case(case)
    assert len(calls) == 1
    assert calls[0]["T_wall"] == 300.0


def test_tpmc_runs_once(tmp_path, monkeypatch):
    case = _case(tmp_path, ("compare", "compare_moments"),
                 edits=[("T_wall = 300.0", "T_wall = 450.0"),
                        ("particles = 200000", "particles = 2000"), ("grid = 10", "grid = 4")])
    calls = _count(monkeypatch, "run_tpmc")
    out = run_case(case)
    assert len(calls) == 1
    assert calls[0]["T_wall"] == 450.0 and calls[0]["grid"] == (4, 4)
    assert calls[0]["n_particles"] == 2000 and calls[0]["seed"] == 12345
    assert out["cells"]["n"].shape == (16,) and out["mc"]["cells"]["n"].shape == (16,)
    assert list(out["figures"]) == ["compare", "compare_moments"]


def test_compare_without_grid(tmp_path, monkeypatch):
    case = _case(tmp_path, ("compare",), edits=[("particles = 200000", "particles = 2000")])
    calls = _count(monkeypatch, "run_tpmc")
    out = run_case(case)
    assert len(calls) == 1 and calls[0]["grid"] is None
    assert "cells" not in out


def test_empty_gate_runs(tmp_path):
    case = _case(tmp_path, ("results", "moments"), _set_gate(BASE, "gate2", "maxwellians = []"))
    out = run_case(case)
    assert out["det"]["leaving"]["gate2"] > 0          # gas from gate1 leaves through gate2


def test_mesh_figure(tmp_path, monkeypatch):
    case = _case(tmp_path, ("mesh",))
    _forbid(monkeypatch, "run_model", "run_tpmc")
    out = run_case(case)
    assert list(out["figures"]) == ["mesh"]


# ---- main: saving and the command line ----------------------------------------

def test_save_writes_folder(tmp_path, capsys):
    path = _case_file(tmp_path, ("results", "moments", "save"))
    d = run.main([str(path)], root=tmp_path)
    assert d.parent == tmp_path / "results"
    assert {f.name for f in d.iterdir()} == {"case.toml", "results.png", "moments.png", "summary.txt"}
    assert (d / "case.toml").read_bytes() == path.read_bytes()
    summary = (d / "summary.txt").read_text(encoding="utf-8")
    assert "pumped" in summary and "probe (0.25, 0.25)" in summary
    assert "pumped" in capsys.readouterr().out          # also printed to the screen


def test_same_second_no_overwrite(tmp_path, monkeypatch):
    from datetime import datetime
    monkeypatch.setattr(run, "_now", lambda: datetime(2026, 12, 4, 15, 30, 12))
    a, b = run.new_results_dir(tmp_path), run.new_results_dir(tmp_path)
    assert a.name == "2026-12-04_153012" and b.name == "2026-12-04_153012_2"
    assert a.is_dir() and b.is_dir()


def test_no_save_no_folder(tmp_path, monkeypatch):
    shown = []
    monkeypatch.setattr(run.plt, "show", lambda: shown.append(1))
    path = _case_file(tmp_path, ("results",))
    assert run.main([str(path)], root=tmp_path) is None
    assert shown == [1]
    assert not (tmp_path / "results").exists()


def test_bad_file_message(tmp_path):
    path = _write(tmp_path, _edit(BASE, ("zeta =", "zetta =")))
    with pytest.raises(ValueError, match=r"model\.zetta"):
        run.main([str(path)], root=tmp_path)
    assert not (tmp_path / "results").exists()


def test_default_file(tmp_path, monkeypatch):
    seen = []
    monkeypatch.setattr(run, "run_case", lambda case: seen.append(case["path"]) or {"figures": {}})
    monkeypatch.setattr(run.plt, "show", lambda: None)
    run.main([], root=tmp_path)
    assert seen == [ROOT / "case.toml"]


def test_saved_copy_is_the_file_as_read(tmp_path, monkeypatch):
    path = _case_file(tmp_path, ("results", "save"))
    original = path.read_bytes()

    def edit_during_run(case):
        path.write_text("edited while running", encoding="utf-8")
        return {"figures": {}}
    monkeypatch.setattr(run, "run_case", edit_during_run)
    d = run.main([str(path)], root=tmp_path)
    assert (d / "case.toml").read_bytes() == original


def test_flow_defaults_to_arrows():
    assert load_case(REFERENCE)["flow"] == "arrows"             # no [plots] section


@pytest.mark.parametrize("flow", ["arrows", "streamlines", "both"])
def test_flow_from_the_case_file(tmp_path, flow, monkeypatch):
    calls = _count(monkeypatch, "plot_moments")
    case = _case(tmp_path, ("moments",), text=BASE + f'\n[plots]\nflow = "{flow}"\n')
    assert case["flow"] == flow
    run_case(case)
    assert calls == [{"flow": flow}]


@pytest.mark.parametrize("body, match", [
    ('flow = "vectors"', r"plots\.flow.*arrows.*streamlines.*both"),
    ("flow = 1", r"plots\.flow"),
    ('arrows = 1', r"plots\.arrows: unknown key"),
])
def test_bad_plots_section(tmp_path, body, match):
    with pytest.raises(ValueError, match=match):
        load_case(_write(tmp_path, BASE + f"\n[plots]\n{body}\n"))


# ---- review minors ----------------------------------------------------------

@pytest.mark.parametrize("pair, key", [
    (("T_wall = 300.0", "T_wall = nan"), r"model\.T_wall"),
    (("mesh_size = 0.01", "mesh_size = inf"), r"model\.mesh_size"),
], ids=["nan", "inf"])
def test_not_finite_rejected(tmp_path, pair, key):
    _fails(tmp_path, rf"{key}.*finite", pair)


@pytest.mark.parametrize("body, key", [
    ("maxwellians = [ { n = nan, T = 300.0, V = [0.0, 0.0, 0.0] } ]", r"\.n"),
    ("maxwellians = [ { n = 1e19, T = inf, V = [0.0, 0.0, 0.0] } ]", r"\.T"),
    ("maxwellians = [ { n = 1e19, T = 300.0, V = [nan, 0.0, 0.0] } ]", r"\.V"),
], ids=["n", "T", "V"])
def test_maxwellian_not_finite_rejected(tmp_path, body, key):
    with pytest.raises(ValueError, match=rf"gate1.*{key}"):
        load_case(_write(tmp_path, _set_gate(BASE, "gate1", body)))


def test_section_as_plain_value(tmp_path):
    text = re.sub(r"\[model\]\n.*?(?=\n\[)", "", BASE, flags=re.S)
    with pytest.raises(ValueError, match=r"model: must be a \[model\] section"):
        load_case(_write(tmp_path, "model = 1\n" + text))


def test_toml_syntax_error_names_file(tmp_path):
    path = _write(tmp_path, BASE.replace("zeta = 0.3", "zeta = = 0.3"))
    with pytest.raises(ValueError, match=r"case\.toml.*not valid TOML"):
        load_case(path)


def test_bad_file_no_traceback(tmp_path):
    import subprocess
    import sys
    path = _write(tmp_path, _edit(BASE, ("zeta =", "zetta =")))
    p = subprocess.run([sys.executable, str(ROOT / "run.py"), str(path)],
                       capture_output=True, text=True)
    assert p.returncode == 1
    assert "model.zetta" in p.stderr and "Traceback" not in p.stderr


def test_all_off_says_so(tmp_path, capsys):
    run_case(_case(tmp_path))
    assert "nothing switched on in [run]" in capsys.readouterr().out


# ---- T_wall per segment ------------------------------------------------------

TABLE = "T_wall = { pump = 77.0, right = 450.0, top = 300.0, left = 300.0 }"
TABLE_DICT = {"pump": 77.0, "right": 450.0, "top": 300.0, "left": 300.0}


def test_T_wall_table_loads(tmp_path):
    assert _load(tmp_path, ("T_wall = 300.0", TABLE))["T_wall"] == TABLE_DICT


@pytest.mark.parametrize("line, key", [
    ("T_wall = { pump = 77.0, right = 450.0, top = 300.0 }", r"model\.T_wall\.left: missing"),
    ("T_wall = { pump = 77.0, right = 450.0, top = 300.0, left = 300.0, gate1 = 300.0 }",
     r"model\.T_wall\.gate1: unknown key"),
    ("T_wall = { pump = 77.0, right = -1.0, top = 300.0, left = 300.0 }", r"model\.T_wall\.right: must be > 0"),
    ("T_wall = { pump = 77.0, right = nan, top = 300.0, left = 300.0 }", r"model\.T_wall\.right"),
    ('T_wall = { pump = 77.0, right = "hot", top = 300.0, left = 300.0 }', r"model\.T_wall\.right"),
    ("T_wall = [300.0]", r"model\.T_wall: must be a number or a table"),
], ids=["missing", "unknown", "negative", "nan", "text", "list"])
def test_T_wall_table_errors(tmp_path, line, key):
    _fails(tmp_path, key, ("T_wall = 300.0", line))


def test_walls_match_box(tmp_path):
    # the T_wall table names come from the geometry; for the box these four
    from radiosity.geometry import box_geometry, segment_names
    names = segment_names(box_geometry(), "wall", "pump")
    assert names == ["pump", "right", "top", "left"]
    table = "T_wall = { " + ", ".join(f"{s} = 300.0" for s in names) + " }"
    assert _load(tmp_path, ("T_wall = 300.0", table))["T_wall"] == dict.fromkeys(names, 300.0)


def test_T_wall_table_runs(tmp_path, monkeypatch, capsys):
    case = _case(tmp_path, ("moments", "compare_moments"),
                 edits=[("T_wall = 300.0", TABLE),
                        ("particles = 200000", "particles = 2000"), ("grid = 10", "grid = 4")])
    calls = _count(monkeypatch, "run_tpmc")
    out = run_case(case)
    assert out["det"]["T_wall"] == TABLE_DICT and calls[0]["T_wall"] == TABLE_DICT
    assert "T_wall pump 77 K, right 450 K, top 300 K, left 300 K" in capsys.readouterr().out


def test_moments_figure_centred_on_mean_wall_T(tmp_path):
    from matplotlib.colors import TwoSlopeNorm
    from radiosity.walls import mean_wall_temperature
    out = run_case(_case(tmp_path, ("moments",), edits=[("T_wall = 300.0", TABLE)]))
    det = out["det"]
    norms = [c.norm for ax in out["figures"]["moments"].axes for c in ax.collections
             if isinstance(c.norm, TwoSlopeNorm)]
    expected = mean_wall_temperature(det["panels"], det["T_panel"])
    assert expected != pytest.approx(300.0)
    assert norms and all(nm.vcenter == pytest.approx(expected, rel=1e-12) for nm in norms)


# ---- geometry from the input file ----------------------------------------------

from radiosity.geometry import box_geometry, load_geometry, segment_names

STEP_FILE = ROOT / "geometries" / "step.toml"


def _with_geometry(text, geometry):
    return _edit(text, ("zeta = 0.3", f'zeta = 0.3\ngeometry = "{geometry}"'))


def test_geometry_omitted_is_box():
    c = load_case(REFERENCE)
    assert c["geometry"]["title"] == "box"
    assert np.array_equal(c["geometry"]["corners"], box_geometry()["corners"])
    assert run.describe(c).splitlines()[0] == "geometry box"


def test_geometry_relative_to_case_file(tmp_path):
    (tmp_path / "shapes").mkdir()
    (tmp_path / "shapes" / "step.toml").write_text(STEP_FILE.read_text(encoding="utf-8"), encoding="utf-8")
    c = load_case(_write(tmp_path, _with_geometry(BASE, "shapes/step.toml")))
    assert c["geometry"]["path"] == tmp_path / "shapes" / "step.toml"
    assert np.array_equal(c["geometry"]["corners"], load_geometry(STEP_FILE)["corners"])


JT_TABLE = "T_wall = { inner_wall = 812.0, pump = 812.0, outer_wall = 812.0, dome = 812.0 }"


def test_jt60sa_case_loads(tmp_path):
    c = load_case(ROOT / "case_jt60sa.toml")
    assert segment_names(c["geometry"], "wall", "pump") == ["inner_wall", "pump", "outer_wall", "dome"]
    assert segment_names(c["geometry"], "gate") == ["gate1", "gate2"]
    assert (c["T_wall"], c["grid"]) == (812.0, 30)
    text = (ROOT / "case_jt60sa.toml").read_text(encoding="utf-8")
    text = text.replace('geometry = "geometries/', f'geometry = "{(ROOT / "geometries").as_posix()}/')
    text, k = re.subn(r"^T_wall = .*$", JT_TABLE, text, flags=re.M)
    assert k == 1
    assert load_case(_write(tmp_path, text))["T_wall"] == dict.fromkeys(
        ["inner_wall", "pump", "outer_wall", "dome"], 812.0)
    bad = text.replace("dome = 812.0 }", "dome = 812.0, left = 300.0 }")
    with pytest.raises(ValueError, match=r"model\.T_wall\.left: unknown key"):
        load_case(_write(tmp_path, bad))


def test_gate_sections_follow_geometry(tmp_path):
    text = re.sub(r"\[gate2\]\n.*?(?=\n\[)", "", _with_geometry(BASE, STEP_FILE.as_posix()), flags=re.S)
    with pytest.raises(ValueError, match="gate2: missing"):
        load_case(_write(tmp_path, text))
    # a geometry whose gates have other names wants those sections
    renamed = STEP_FILE.read_text(encoding="utf-8").replace('name = "gate2"', 'name = "gate_top"')
    (tmp_path / "renamed.toml").write_text(renamed, encoding="utf-8")
    with pytest.raises(ValueError) as e:
        load_case(_write(tmp_path, _with_geometry(BASE, "renamed.toml")))
    assert "gate_top: missing" in str(e.value) and "gate2: unknown key" in str(e.value)


CLOCKWISE = """title = "clockwise"
unit = "m"
[[segment]]
name = "gate1"
role = "gate"
points = [[0.0, 0.0]]
[[segment]]
name = "wall"
role = "wall"
points = [[0.0, 1.0], [1.0, 1.0]]
[[segment]]
name = "pump"
role = "pump"
points = [[1.0, 0.0]]
"""


@pytest.mark.parametrize("value, match", [
    ('"nowhere.toml"', r"model\.geometry: file not found: .*nowhere\.toml"),
    ('"cw.toml"', r"model\.geometry: .*cw\.toml: .*counter-clockwise"),
    ("3", r"model\.geometry: must be a path \(text\), got 3"),
], ids=["missing", "clockwise", "number"])
def test_bad_geometry_in_case(tmp_path, value, match):
    (tmp_path / "cw.toml").write_text(CLOCKWISE, encoding="utf-8")
    text = _edit(BASE, ("zeta = 0.3", f"zeta = 0.3\ngeometry = {value}"))
    with pytest.raises(ValueError, match=match):
        load_case(_write(tmp_path, text))


def test_probe_printed(tmp_path, capsys):
    run_case(_case(tmp_path, ("moments",)))
    assert re.search(r"probe \(0\.25, 0\.25\): n [0-9.e+]+ m\^-3, u \(.*\) m/s, T .* K, p .* Pa",
                     capsys.readouterr().out)
    # a geometry without a probe: no probe line
    no_probe = re.sub(r"^probe = .*$", "", STEP_FILE.read_text(encoding="utf-8"), flags=re.M)
    (tmp_path / "noprobe.toml").write_text(no_probe, encoding="utf-8")
    run_case(_case(tmp_path, ("moments",), text=_with_geometry(BASE, "noprobe.toml")))
    out = capsys.readouterr().out
    assert not any(line.startswith("probe (") for line in out.splitlines())
    assert out.splitlines()[0].startswith("geometry ")


def test_saved_run_keeps_its_geometry(tmp_path):
    # final review: the saved case.toml names its geometry relative to itself, so the
    # geometry file is saved next to it at that place, and the summary names the file
    (tmp_path / "shapes").mkdir()
    (tmp_path / "shapes" / "step.toml").write_text(STEP_FILE.read_text(encoding="utf-8"), encoding="utf-8")
    path = _case_file(tmp_path, ("results", "save"), text=_with_geometry(BASE, "shapes/step.toml"))
    d = run.main([str(path)], root=tmp_path / "out")
    assert (d / "shapes" / "step.toml").read_bytes() == (tmp_path / "shapes" / "step.toml").read_bytes()
    assert np.array_equal(load_case(d / "case.toml")["geometry"]["corners"],
                          load_geometry(STEP_FILE)["corners"])
    first = (d / "summary.txt").read_text(encoding="utf-8").splitlines()[0]
    assert first.startswith("geometry step") and "step.toml" in first


# Gate absorbance and T_reflect per gate section

GATE = "maxwellians = [ { n = 1e19, T = 300.0, V = [0.0, 0.0, 0.0] } ]"


def _gates(g1_extra="", g2_extra="", g2_body=GATE):
    """BASE with both gate sections rewritten, plus extra lines per gate."""
    t = _set_gate(BASE, "gate1", GATE + "\n" + g1_extra)
    return _set_gate(t, "gate2", g2_body + "\n" + g2_extra)


def test_gate_absorbance_keys(tmp_path):
    case = _case(tmp_path, text=_gates("absorbance = 0\nT_reflect = 700", "absorbance = 1"))
    assert case["absorbance"] == {"gate1": 0.0, "gate2": 1.0}
    assert isinstance(case["absorbance"]["gate1"], float)
    assert case["T_reflect"] == {"gate1": 700.0}


def test_gate_absorbance_optional(tmp_path):
    case = _case(tmp_path)
    assert case["absorbance"] == {} and case["T_reflect"] == {}


@pytest.mark.parametrize("extra, msg", [
    ("absorbance = 1.2", "gate1.absorbance: must be between 0 and 1"),
    ("absorbance = 'x'", "gate1.absorbance: must be a finite number"),
    ("T_reflect = 0", "gate1.T_reflect: must be > 0"),
])
def test_gate_absorbance_errors(tmp_path, extra, msg):
    with pytest.raises(run.CaseError, match=re.escape(msg)):
        _case(tmp_path, text=_gates(extra))


def test_reflecting_gate_without_inflow_needs_T_reflect(tmp_path):
    with pytest.raises(run.CaseError, match="gate2.*T_reflect"):
        _case(tmp_path, text=_gates(g2_body="maxwellians = []", g2_extra="absorbance = 0.5"))


def test_no_sink_is_a_case_error(tmp_path):
    with pytest.raises(run.CaseError, match="no sink"):
        _case(tmp_path, text=_gates("absorbance = 0", "absorbance = 0"),
              edits=[("zeta = 0.3", "zeta = 0.0")])


def test_describe_and_run_show_absorbance(tmp_path, capsys):
    case = _case(tmp_path, on=("results",), text=_gates("absorbance = 0.5"))
    assert "gate1: absorbance 0.5" in run.describe(case)
    run_case(case)
    assert any(l.startswith("gate1: re-emitted at ") for l in capsys.readouterr().out.splitlines())
