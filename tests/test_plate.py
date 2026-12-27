"""Thin plates in the gas that let part of it through (radiosity/geometry.py, dvm.Mesh)."""
from pathlib import Path

import numpy as np
import pytest

from collisions import atoms, dvm, fluid, moc, model
from radiosity.geometry import box_geometry, check_geometry, load_geometry
from radiosity.mesh import build_mesh
from radiosity.solver import run_model

ROOT = Path(__file__).resolve().parent.parent
REST = {"V": np.zeros(3)}
GAS = {g: [{"n": 2e19, "T": 500.0, **REST}] for g in ("gate1", "gate2")}
D = {g: [{"n": 2e18, "T": 11600.0, **REST}] for g in GAS}


SPLIT = ((0, 0), (0.15, 0.5))                   # gate 1 in front of it, gate 2 and the pump behind it


def room(through=(0.5, 0.5), role="wall", points=((0, 0), (0.5, 0.5))):
    """The box with a plate, by default from corner to corner: both gates in front of it, the pump behind it."""
    g = box_geometry()
    g["plates"] = [{"name": "grid", "role": role, "points": np.array(points, float), "through": through}]
    check_geometry(g, "test")
    return g


def grid(geometry, h=0.06, dirs=12):
    panels, nodes, tri, _ = build_mesh(geometry, h)
    return dvm.Mesh(nodes, tri, panels, dirs)


def test_panels_of_a_plate():
    p = build_mesh(room((0.2, 0.7)), 0.06)[0]
    front, back = p["label"] == "plate front", p["label"] == "plate back"
    assert front.sum() == back.sum() > 5 and np.isclose(p["length"][front].sum(), 0.5 * 2**0.5)
    assert np.allclose(p["normal"][front], [-(0.5**0.5), 0.5**0.5]) and np.allclose(p["normal"][back], -p["normal"][front])
    assert (p["through"][front] == 0.2).all() and (p["through"][back] == 0.7).all() and (p["through"][~front & ~back] == 0).all()
    assert (p["p0"][front] == p["p1"][back]).all()


@pytest.mark.parametrize("kind", ["none", "eirene", "real"])
def test_open_plate_is_no_plate(kind):
    m = grid(room((1.0, 1.0)))
    n = m.B - 2 * (m.panels["label"] == "plate back").sum()
    bare = dvm.Mesh(m.xy, m.tri, {k: v[:n] for k, v in m.panels.items() if k != "through"}, 12)          # the same triangles
    kw = {"ratio": 4} if kind == "real" else {}
    a, b = (model.solve(None, 0.06, GAS, collisions=kind, mesh=x, tol=1e-8, **kw) for x in (m, bare))
    assert np.allclose(a["n"], b["n"], rtol=1e-6) and np.allclose(a["T"], b["T"], rtol=1e-6)
    a, b = (atoms.solve(None, 0.06, GAS, atoms=D, collisions=kind, mesh=x, reflection=atoms.Reflection(fixed=(0.3, 0.5)), rate=None if kind == "none" else model.rate_eirene) for x in (m, bare))
    assert np.allclose(a["atoms"]["n"], b["atoms"]["n"], rtol=1e-4) and np.allclose(a["n"], b["n"], rtol=1e-4)


@pytest.mark.parametrize("kind", ["none", "eirene", "real"])
@pytest.mark.parametrize("through", [(0.5, 0.5), (0.0, 0.0), (0.9, 0.9)])
def test_gas_in_equilibrium_does_not_feel_a_plate(kind, through):
    """Exact: gas at rest at the temperature of all walls is uniform, whatever stands in it."""
    kw = {"ratio": 4} if kind == "real" else {}
    s = model.solve(room(through, points=SPLIT), 0.06, {g: [{"n": 2e19, "T": 300.0, **REST}] for g in GAS}, collisions=kind, zeta_pump=0.0, D=12, tol=1e-7, **kw)
    assert np.allclose(s["n"], 2e19, rtol=3e-4) and np.allclose(s["T"], 300, rtol=3e-4)


@pytest.mark.parametrize("kind", ["none", "eirene", "real"])
def test_nothing_is_lost(kind):
    s = atoms.solve(room((0.3, 0.6)), 0.06, GAS, atoms=D, collisions=kind, reflection=atoms.Reflection(fixed=(0.3, 0.5)), D=12)
    a, p = s["atoms"], s["mesh"].panels
    assert abs(s["balance"] - 1) < 1e-4 and abs(sum(s["fractions"].values()) - 1) < 1e-4
    plate = np.char.startswith(p["label"], "plate")
    assert (a["stuck"][plate] > 0).all()                                # D turns into D2 on both sides
    assert np.allclose(a["arrive"][plate], a["stuck"][plate] + a["emitted"][plate], rtol=1e-9)


def test_closed_plate_keeps_atoms_out():
    """Nothing goes through: without D2 to begin with, all D from gate 1 stays before the plate and comes back up as D2 through gate 1."""
    s = atoms.solve(room((0.0, 0.0), points=SPLIT), 0.06, GAS, atoms={"gate1": D["gate1"]}, collisions="none", reflection=None, D=12)
    c = s["mesh"].xy[s["mesh"].tri].mean(1)
    assert s["D"]["pumped"] == 0 and s["D"]["gate2"] == 0 and s["atoms"]["n"][0.3 * c[:, 1] < c[:, 0]].max() < 1e-6 * s["atoms"]["n"].max()


@pytest.mark.parametrize("kind", ["eirene", "real"])
def test_closed_off_without_gas_is_refused(kind):
    """Both gates on one side of a closed plate: nothing gets behind it. A clear message instead of a crash; a crack, a source there or no collisions are fine."""
    atom = dict(atoms=D, reflection=atoms.Reflection(fixed=(0.3, 0.5)))
    for f, more in ((model.solve, {}), (atoms.solve, atom)):
        with pytest.raises(ValueError, match="no gas gets to 0.125 m"):
            f(room((0.0, 0.0)), 0.06, GAS, collisions=kind, D=12, **more)
        with pytest.raises(ValueError, match="no gas gets to"):          # open the wrong way only
            f(room((0.0, 1.0)), 0.06, GAS, collisions=kind, D=12, **more)
        assert abs(sum(f(room((0.02, 0.0)), 0.06, GAS, collisions=kind, D=12, **more)["fractions"].values()) - 1) < 1e-3
    s = atoms.solve(room((0.0, 0.0), points=SPLIT), 0.06, GAS, collisions=kind, D=12, atoms={"gate1": D["gate1"]}, reflection=atom["reflection"])     # D on one side only
    assert abs(s["balance"] - 1) < 1e-3 and s["D"]["gate2"] < 1e-9 and np.isfinite(s["T"]).all()


def test_plate_that_pumps():
    """All that hits the front of a pump plate with capture 1 is gone, from behind it is open."""
    s = model.solve(room((0.0, 1.0), role="pump", points=SPLIT), 0.06, {"gate1": GAS["gate1"], "gate2": []}, collisions="none", zeta_pump=1.0, D=12)
    c = s["mesh"].xy[s["mesh"].tri].mean(1)
    assert abs(sum(s["fractions"].values()) - 1) < 1e-6 and s["fractions"]["gate2"] < 1e-9 and s["n"][0.3 * c[:, 1] < c[:, 0]].max() < 1e-6 * s["n"].max()


def test_run10_with_its_two_plates():
    """Free-standing pump plate and half transparent plate 74, as in EIRENE."""
    geo = load_geometry(ROOT / "geometries/jt60sa_subdivertor_run10_plates.toml")
    s = atoms.solve(geo, 0.05, GAS, atoms=D, collisions="eirene", reflection=atoms.Reflection(fixed=(0.1, 0.1)), zeta_pump=0.05, T_wall=812.0, D=12)
    pump = s["mesh"].panels["label"] == "pump"
    assert abs(s["balance"] - 1) < 3e-4 and np.isclose(s["mesh"].panels["length"][pump].sum(), np.hypot(0.2214, 0.2214))
    assert s["atoms"]["caught"][~pump & ~np.char.startswith(s["mesh"].panels["label"], "gate")].sum() == 0


def test_who_does_not_know_plates_says_so():
    for f in (lambda: run_model(0.05, geometry=room()), lambda: moc.solve(room(), 0.05, GAS), lambda: fluid.solve(room(), 0.05, GAS)):
        with pytest.raises(ValueError, match="plates"):
            f()


def test_file(tmp_path):
    box = """unit = "m"\n[[segment]]\nname = "pump"\nrole = "pump"\npoints = [[0, 0]]\n[[segment]]\nname = "right"\nrole = "wall"\npoints = [[1, 0]]
[[segment]]\nname = "gate1"\nrole = "gate"\npoints = [[1, 1]]\n[[segment]]\nname = "left"\nrole = "wall"\npoints = [[0, 1]]\n[[plate]]\n"""
    f = tmp_path / "a.toml"
    f.write_text(box + 'name = "grid"\npoints = [[0, 0], [0.5, 0.5], [0.5, 0.9]]\nthrough = [0.5, 0]')
    x = load_geometry(f)["plates"][0]
    assert x["through"] == (0.5, 0.0) and x["role"] == "wall" and x["points"].shape == (3, 2)
    for bad, text in (("name = 'pump'\npoints = [[0, 0], [1, 1]]", "name of its own"), ("name = 'x'\npoints = [[0, 0], [2, 2]]", "nor inside"), ("name = 'x'\npoints = [[0, 0], [0.5, 0.5]]\nthrough = 2", "through"),
                      ("name = 'x'\npoints = [[0, 0], [1, 0]]", "leaves"), ("name = 'x'\npoints = [[0.5, 0.5]]", "at least two"), ("name = 'x'\nrole = 'gate'\npoints = [[0, 0], [1, 1]]", "role"),
                      ("name = 'x'\npoints = [[0, 0], [1, 1]]\n[[plate]]\nname = 'y'\npoints = [[0, 1], [1, 0]]", "crosses")):
        f.write_text(box + bad)
        with pytest.raises(ValueError, match=text):
            load_geometry(f)
