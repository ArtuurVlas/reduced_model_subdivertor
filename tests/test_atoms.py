"""D atoms next to D2 (collisions/atoms.py)."""
from pathlib import Path

import numpy as np
import pytest

from collisions import atoms, dvm, model
from collisions.atoms import M_D, M_D2, Reflection
from radiosity.geometry import box_geometry
from radiosity.mesh import build_mesh
from radiosity.solver import panel_zeta, run_model, solve_radiosity
from radiosity.constants import K_B

TRIM = Path("/data/leuven/380/vsc38070/solps-iter/modules/Eirene/Database/Surfacedata/TRIM/D_on_W")
GEO, REST = box_geometry(), (0.0, 0.0, 0.0)
D_IN = {"gate1": [{"n": 1e18, "T": 20000.0, "V": (0, 0, 3000.0)}], "gate2": [{"n": 5e17, "T": 3000.0, "V": REST}]}
D2_IN = {"gate1": [{"n": 3e18, "T": 1000.0, "V": REST}], "gate2": [{"n": 5e18, "T": 600.0, "V": REST}]}


@pytest.fixture(scope="module")
def mesh():
    panels, nodes, triangles, _ = build_mesh(GEO, 0.05)
    return dvm.Mesh(nodes, triangles, panels, 24)


def flux(gas, mass):
    return sum(x["n"] * np.sqrt(8 * K_B * x["T"] / np.pi / mass) / 4 for x in gas)


@pytest.fixture(scope="module")
def nuclei():
    """The view factor model for the same nuclei: a D counts once, a D2 twice."""
    # one temperature and mass for all, density set so that the flux is the wanted one: the view factor model only knows fluxes
    unit = np.sqrt(8 * K_B * 300 / np.pi / M_D2) / 4
    gates = {g: [{"n": (flux(D_IN[g], M_D) + 2 * flux(D2_IN[g], M_D2)) / unit, "T": 300.0, "V": REST}] for g in D_IN}
    return run_model(mesh_size=0.05, geometry=GEO, gates=gates)


walls = [None, Reflection(fixed=(0.1, 0.1)), Reflection(fixed=(0.8, 0.9)), pytest.param("table", marks=pytest.mark.skipif(not TRIM.exists(), reason="no TRIM files"))]


@pytest.mark.parametrize("wall", walls)
def test_without_collisions_nuclei_as_view_factors(mesh, nuclei, wall):
    """Cosine walls and equal capture of D and D2: where the nuclei leave does not depend on reflection at all."""
    s = atoms.solve(GEO, 0.05, D2_IN, atoms=D_IN, collisions="none", reflection=Reflection(table=TRIM, lowest=1.0) if wall == "table" else wall, mesh=mesh)
    assert s["balance"] == pytest.approx(1, abs=2e-6)
    assert s["fractions"]["pumped"] == pytest.approx(nuclei["pumped_fraction"], rel=1e-3)
    for g, x in nuclei["leaving_fraction"].items():
        assert s["fractions"][g] == pytest.approx(x, rel=1e-3)
    a = s["atoms"]
    assert a["caught"].sum() + a["stuck"].sum() == pytest.approx(a["inflow"].sum(), rel=1e-7)


def test_share_of_atoms_as_view_factors(mesh):
    """The same chance of reflection for every energy: D per panel from view factors alone."""
    r = 0.6
    s = atoms.solve(GEO, 0.05, D2_IN, atoms=D_IN, collisions="none", reflection=Reflection(fixed=(r, 0.5), lowest=0), mesh=mesh)
    v = run_model(mesh_size=0.05, geometry=GEO, gates={g: [{**x, "n": x["n"] * 2**0.5} for x in y] for g, y in D_IN.items()})         # the same flux with the mass of D2
    back = np.where(v["zeta"] == 1, 0.0, r)
    arrive = v["F"].T @ solve_radiosity(v["F"], v["Y"], 1 - back) + v["Y"]
    np.testing.assert_allclose(s["atoms"]["arrive"], arrive, rtol=0.02)
    assert s["atoms"]["arrive"].sum() == pytest.approx(arrive.sum(), rel=1e-3)
    np.testing.assert_allclose(s["atoms"]["stuck"], ((1 - v["zeta"] - back) * s["atoms"]["arrive"]), rtol=1e-6)
    # energy: half of it kept per reflection, none lost anywhere else
    assert s["atoms"]["energy_emitted"].sum() == pytest.approx(0.5 * (s["atoms"]["energy_arrive"] * back).sum(), rel=1e-3)
    assert s["atoms"]["energy_arrive"].sum() == pytest.approx(s["atoms"]["energy_in"].sum() + s["atoms"]["energy_emitted"].sum(), rel=1e-6)


def test_pump_that_treats_atoms_differently(mesh):
    s = atoms.solve(GEO, 0.05, D2_IN, atoms=D_IN, collisions="none", mesh=mesh, zeta_pump=0.3, zeta_pump_atoms=0.05)
    pump = mesh.panels["label"] == "pump"
    np.testing.assert_allclose(s["atoms"]["caught"][pump], 0.05 * s["atoms"]["arrive"][pump])
    assert s["balance"] == pytest.approx(1, abs=2e-6)


def test_without_atoms_it_is_the_model_for_molecules(mesh):
    a = atoms.solve(GEO, 0.05, D2_IN, collisions="eirene", mesh=mesh)
    b = model.solve(GEO, 0.05, D2_IN, collisions="eirene", mesh=mesh)
    assert a["fractions"] == pytest.approx(b["fractions"], rel=1e-9)        # sums over threads: not equal to the last digit


def test_one_gas_in_equilibrium_stays_so(mesh):
    """All walls and gates at 300 K, one density: nothing happens, with and without its own collisions."""
    zeta = panel_zeta(mesh.panels, 0.0)
    gas = atoms.Gas(mesh, {g: [{"n": 1e19, "T": 300.0}] for g in D_IN}, mass=M_D, zeta=zeta, T_low=300.0, T_top=300.0, thermal=np.full(mesh.B, 300.0))
    for own in (None, lambda T: np.full_like(T, 5e-16)):
        s = gas.solve(own=own)
        np.testing.assert_allclose(s["n"], 1e19, rtol=3e-4)
        np.testing.assert_allclose(s["T"], 300, rtol=3e-4)
        assert np.abs(s["u"]).max() < 3e-4 * gas.v0


@pytest.mark.skipif(not TRIM.exists(), reason="no TRIM files")
def test_reflection_table():
    """Numbers of the file D_on_W, read by eye: first block 1 eV, 0 degrees; second 30 degrees."""
    r = Reflection(table=TRIM, lowest=1.0)
    assert len(r.E) == 12 and len(r.angle) == 7
    assert r.rows(1.0, 1.0) == pytest.approx(0.64) and r.rows(1.0, np.cos(np.pi / 6)) == pytest.approx(0.66)
    assert r.energy(1.0, 1.0, np.array([0.1, 0.5, 0.9])) == pytest.approx([0.35459, 0.70723, 0.85381])
