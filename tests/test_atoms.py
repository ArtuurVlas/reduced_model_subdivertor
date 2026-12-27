"""D atoms next to D2 (collisions/atoms.py)."""
from pathlib import Path

import numpy as np
import pytest

from collisions import atoms, dvm, model
from collisions.atoms import EV, M_D, M_D2, Reflection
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


# ---------------------------------------------------------------- collisions of D with D2
def dense(f):
    return {g: [{**x, "n": f * x["n"]} for x in v] for g, v in D2_IN.items()}


@pytest.mark.parametrize("how", [dict(collisions="eirene", symmetric=True), dict(collisions="real"), dict(collisions="real", cross="iaea")])
def test_collisions_keep_nuclei_momentum_and_energy(mesh, how):
    s = atoms.solve(GEO, 0.05, dense(5), atoms=D_IN, reflection=Reflection(fixed=(0.5, 0.8)), mesh=mesh, **how)
    assert s["balance"] == pytest.approx(1, abs=1e-5)
    lost, got = s["exchange"]["energy"]
    assert lost > 0 and got == pytest.approx(lost, rel=1e-4)
    np.testing.assert_allclose(*s["exchange"]["momentum"], atol=1e-4 * np.abs(s["exchange"]["momentum"][0]).max())
    # what the walls and gates see: the D bring in more energy than they carry off, by what they give to the D2
    a = s["atoms"]
    assert (a["energy_in"] + a["energy_emitted"] - a["energy_arrive"]).sum() == pytest.approx(lost, rel=5e-3)


def test_eirene_does_not_keep_energy(mesh):
    """EIRENE's rate for D2 on D is smaller than for D on D2 above 0.1 eV: up to 1 - 4^-0.25 = 29 % of what D loses is gone."""
    s = atoms.solve(GEO, 0.05, D2_IN, atoms=D_IN, collisions="eirene", mesh=mesh)
    lost, got = s["exchange"]["energy"]
    assert 0.70 < got / lost < 0.95


def test_rates_of_eirene():
    """k = exp(-20.669) T^0.25 cm^3/s for D on D2 at 1 eV; D2 on D 4^0.25 smaller; the same below 0.1 eV."""
    T, z = np.array([EV / K_B, 300.0]), np.zeros((2, 2))
    gas = (np.ones(2), z, T)
    (d, *_), (m, *_) = atoms.Rates("eirene").meet(gas, gas)
    assert d[0] == pytest.approx(1e-6 * np.exp(-20.669)) and d[0] / m[0] == pytest.approx(2**0.5) and d[1] == m[1]


def test_real_rates_give_the_published_properties():
    """Diffusion of H in H2 at 293 K and 1 atm (first order): 2.2 cm^2/s from this cross section (measured 1.8 +- 0.13, see the design note); viscosity of H at 4990 K: 5.5e-5 Pa s measured
    (Vargaftik, as quoted in arXiv 1304.4010, Table 2), the cross section is known to give it 5-15 % low. Isotopes: the same cross section at the same energy."""
    m = M_D / 2
    rate = atoms.pair_rate(atoms.speed_rate(atoms.CROSS_PAIR["phelps"], m * 2 / 3))
    x = rate(np.array([K_B * 293 * (1 / m + 1 / (2 * m))]), np.zeros(1))[0]
    diffusion = K_B * 293 / (m * 2 / 3 * x * 101325 / (K_B * 293))
    assert diffusion == pytest.approx(2.2e-4, rel=0.03)
    viscosity = K_B * 4990 / atoms.own_rate(atoms.speed_rate(atoms.CROSS_OWN, m / 2), m)(4990)
    assert viscosity == pytest.approx(5.5e-5, rel=0.15)


def test_after_a_collision_as_drawn():
    """Mean velocity, temperature, stress and heat of what comes out of a collision with a rate that does not depend on speed, against pairs drawn at random."""
    rng, N, m, k = np.random.default_rng(1), 1_000_000, 1.0, 2.0
    # skewed, not isotropic
    a = np.stack([rng.exponential(1.0, N), 0.5 * rng.normal(size=N), rng.normal(size=N)], 1)
    b = np.stack([2 - 0.7 * rng.exponential(1.0, N), rng.normal(size=N) + 1, 0.3 * rng.normal(size=N)], 1)

    def fields(v, m):
        u = v.mean(0)
        c = v - u
        var, T = c.T @ c / N, (c**2).sum() / N * m / (3 * K_B)
        h = (c * (c**2).sum(1)[:, None]).mean(0)
        return np.ones(1), u[None, :2], np.array([T]), np.array([[var[0, 0] - K_B * T / m, var[0, 1], var[1, 1] - K_B * T / m]]), h[None, :2]

    e = rng.normal(size=(N, 3))
    e *= (np.sqrt(((a - b)**2).sum(1)) / np.sqrt((e**2).sum(1)))[:, None]
    centre = (m * a + k * b) / (m + k)
    out = atoms.Pair(m, k, lambda g: 0 * g + 1.0)(fields(a, m), fields(b, k))
    for (r, u, T, dev, heat), v, mass in ((out[0], centre + k / (m + k) * e, m), (out[1], centre - m / (m + k) * e, k)):
        _, u_, T_, dev_, heat_ = fields(v, mass)
        assert r[0] == pytest.approx(1, rel=1e-6)
        np.testing.assert_allclose(u, u_, atol=0.005)
        np.testing.assert_allclose(T, T_, rtol=0.005)
        np.testing.assert_allclose(dev, dev_, atol=0.01)
        np.testing.assert_allclose(heat, heat_, atol=0.05)


CHECKS = Path(__file__).parents[1] / "docs/research/reference_checks"


@pytest.fixture(scope="module")
def plates():
    import importlib.util
    spec = importlib.util.spec_from_file_location("atoms_plates", CHECKS / "atoms_plates.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("delta", [0.1, 1, 10])
def test_neon_and_argon_between_plates(plates, delta):
    """Shear stress and heat flux of the linearised Boltzmann equation, Ho et al. 2016, Tables 2 and 5, half Ne and half Ar."""
    a = plates.plates(delta, 0.5, dU=0.05, dT=0.05, tol=1e-6)
    assert a["P"] == pytest.approx(plates.P_LBE[delta][1], rel=0.035)
    assert a["q"] == pytest.approx(plates.Q_LBE[delta][1], rel=0.035)


@pytest.mark.parametrize("delta", [0.1, 1, 10])
def test_two_halves_of_a_gas_are_the_gas(plates, delta):
    """Two gases with the same mass and cross section: the same shear stress and heat flux as one gas with only its own collisions."""
    q = np.pi * plates.S1**2
    whole, halves = (plates.plates(delta, share, dU=0.05, dT=0.05, masses=(plates.M1,) * 2, cross=(q,) * 3, tol=1e-6) for share in (1 - 1e-9, 0.5))
    assert halves["P"] == pytest.approx(whole["P"], rel=0.015)
    assert halves["q"] == pytest.approx(whole["q"], rel=0.03)
