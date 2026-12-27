"""The switch between EIRENE's collisions, real D2 and none (collisions/model.py)."""
import shutil

import numpy as np
import pytest

if shutil.which("gcc") is None:
    pytest.skip("no C compiler", allow_module_level=True)

from collisions import dvm, groups, model
from collisions.coupling import return_sources
from collisions.gas import rate_d2, rate_eirene
from radiosity.geometry import box_geometry

GEO, KW = box_geometry(), dict(D=12)
COLD = {"gate1": {"n": 2e19, "T": 300.0}, "gate2": {"n": 1e19, "T": 300.0}}
MIX = {"gate1": [{"n": 2e19, "T": 300.0}, {"n": 1e18, "T": 20000.0}], "gate2": {"n": 1e19, "T": 300.0}}
values = lambda s: [*s["fractions"].values()]


def up(s):
    """per gate: molecules and energy per second that go up"""
    return np.array([[g["flux"].sum(), (g["flux"] * g["energy"]).sum()] for g in s["gates"].values()])


def test_rate_of_eirene():
    np.testing.assert_allclose(rate_eirene(np.array([100.0, 300.0, 2300.0])), dvm.RATE_EIRENE, rtol=1e-3)
    assert rate_eirene(23210.0) == pytest.approx(np.exp(-20.945) * 1e-6, rel=1e-3)         # 2 eV: the formula at 1 eV


def test_every_choice_is_its_solver():
    a = {c: model.solve(GEO, 0.05, COLD, collisions=c, tol=1e-6, **KW) for c in model.COLLISIONS}
    b = {"eirene": dvm.solve(GEO, 0.05, COLD, rate=dvm.RATE_EIRENE, accelerate=True, tol=1e-6, **KW), "real": groups.solve(GEO, 0.05, COLD, rate=rate_d2, tol=1e-6, **KW),
         "none": dvm.solve(GEO, 0.05, COLD, rate=0, tol=1e-6, **KW)}
    for c in a:
        assert a[c]["collisions"] == c
        np.testing.assert_allclose(values(a[c]), values(b[c]), atol=1e-4)
    assert abs(np.subtract(values(a["eirene"]), values(a["real"]))).max() > 1e-3
    np.testing.assert_allclose(values(model.solve(GEO, 0.05, COLD, tol=1e-6, **KW)), values(a["real"]), rtol=1e-12)     # the default; last digits differ with threads
    with pytest.raises(ValueError, match="must be one of"):
        model.solve(GEO, 0.05, COLD, collisions="bgk")


def test_number_of_speeds_gets_to_every_choice():
    """S was once ignored by "real"."""
    for c in model.COLLISIONS:
        few, many = (model.solve(GEO, 0.05, MIX, collisions=c, S=S, **({"ratio": 2.0} if c == "real" else {}), **KW) for S in (12, 28))
        few, many = (s["cold"] if c == "real" else s for s in (few, many))
        assert [s["gates"]["gate1"]["flux"].shape[-1] for s in (few, many)] == [12, 28], c


@pytest.mark.parametrize("collisions", model.COLLISIONS)
def test_what_goes_up_is_the_fraction(collisions):
    s = model.solve(GEO, 0.05, MIX, collisions=collisions, tol=1e-6, **KW)
    np.testing.assert_allclose(up(s)[:, 0] / s["inflow"], values(s)[1:], atol=1e-5)
    back = return_sources(s)
    for g, (flux, energy) in zip(back, up(s)):
        m = back[g][0]
        assert m["flux"] == pytest.approx(flux, rel=1e-9) and 250 < m["T"] < 20000


def test_hot_molecules_go_up_with_their_energy():
    """So thin that nothing collides: the groups must send up what the solver without collisions does, also in energy."""
    thin = {g: [{**x, "n": x["n"] * 1e-6} for x in (v if isinstance(v, list) else [v])] for g, v in MIX.items()}
    a, b = model.solve(GEO, 0.05, thin, collisions="real", **KW), model.solve(GEO, 0.05, thin, collisions="none", S=28, **KW)
    np.testing.assert_allclose(up(a), up(b), rtol=3e-3)


def test_hot_groups_that_go_up():
    """Dense enough that collisions turn hot molecules round before they reach a wall: number, energy and direction of the hot part, at a gate that takes half."""
    hot = {"gate1": {"n": 4e19, "T": 1500.0}, "gate2": {"n": 2e19, "T": 1000.0}}
    s = model.solve(GEO, 0.05, hot, collisions="real", absorbance={"gate1": 0.5, "gate2": 1.0}, T_reflect={"gate1": 300.0}, **KW)
    P, cold = s["mesh"].panels, s["cold"]["gates"]
    for g, r in s["gates"].items():
        k = len(cold[g]["speed"])
        number, energy = s["hot_up"][g]
        assert number > 0.01 * r["flux"].sum()                                     # there is a hot part to test
        assert r["flux"][:, :, k:].sum() == pytest.approx(number, rel=1e-3)
        assert (r["flux"] * r["energy"])[:, :, k:].sum() == pytest.approx(energy, rel=2e-3)
        d = (P["p1"] - P["p0"])[r["panels"]]
        out = d[:, 1:] * np.cos(r["angle"]) - d[:, :1] * np.sin(r["angle"])        # across the gate; the sign that points out is the one of the cold gas
        sign = np.sign((out * cold[g]["flux"].sum(2)).sum())
        assert abs(r["flux"][:, :, k:][sign * out < -1e-12]).max() == 0


def test_start_and_no_jump_at_a_group_limit():
    """An inflow just below the limit gets the groups of the solution it starts from."""
    warm = lambda T: {g: {**v, "T": T} for g, v in COLD.items()}
    a = model.solve(GEO, 0.05, warm(430.0), collisions="real", accuracy=1e-3, **KW)
    b, c = (model.solve(GEO, 0.05, warm(420.0), collisions="real", accuracy=1e-3, start=x, **KW) for x in (a, None))
    assert len(a["groups"]) == len(b["groups"]) > len(c["groups"]) == 1
    np.testing.assert_allclose(values(b), values(c), atol=2e-3)
    d = model.solve(GEO, 0.05, warm(430.0), collisions="real", accuracy=1e-3, start=b, **KW)            # back again: no new trials
    assert d["chosen"] is a["chosen"]
    np.testing.assert_allclose(values(d), values(a), atol=2e-5)
    e = model.solve(GEO, 0.05, warm(430.0), collisions="eirene", start=a, **KW)              # another choice: only the mesh is used
    assert e["mesh"] is a["mesh"]
