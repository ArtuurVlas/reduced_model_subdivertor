"""dvm.py against published numbers and in another geometry: guards against a model that is only right for the JT-60SA sub-divertor."""
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from radiosity.geometry import load_geometry
from radiosity.solver import run_model

if shutil.which("gcc") is None:
    pytest.skip("needs gcc", allow_module_level=True)
from collisions import dvm

ROOT = Path(__file__).resolve().parents[1]
CHANNEL = ROOT / "docs/research/reference_checks/audit_channel.py"


def errors(case, prandtl, *delta):
    """Differences in % with Sharipov & Seleznev, J. Phys. Chem. Ref. Data 27 (1998) 657, long plane channel, per printed value."""
    out = subprocess.run([sys.executable, str(CHANNEL), case, prandtl, "4", "20", "48", "12", *delta], capture_output=True, text=True, check=True).stdout
    return [float(x) for x in re.findall(r"published [\d.]+ \(([+-][\d.]+) %\)", out)]


def test_channel_flow_published():
    e = errors("poiseuille", "1", "1", "10")
    assert len(e) == 2 and max(map(abs, e)) < 0.6


@pytest.mark.parametrize("prandtl", ["1", "2/3"])
def test_thermal_creep_and_heat_flow_published(prandtl):
    e = errors("creep", prandtl, "1")
    assert len(e) == 2 and max(map(abs, e)) < 1.2


def test_second_geometry():
    """L shape with an inward corner: no collisions = view factor model; with collisions the mesh no longer matters."""
    geo = load_geometry(str(ROOT / "geometries/step.toml"))
    gas = lambda n: {"gate1": {"n": n, "T": 300.0}, "gate2": {"n": n / 2, "T": 300.0}}
    m = run_model(0.02, 0.3, {g: [{**v, "V": np.zeros(3)}] for g, v in gas(1e19).items()}, geometry=geo)
    s = dvm.solve(geo, 0.05, gas(1e19), rate=0, D=48)
    assert s["fractions"]["pumped"] == pytest.approx(m["pumped_fraction"], abs=2e-3)
    a, b = (dvm.solve(geo, h, gas(1e20), D=24, accelerate=True)["fractions"]["pumped"] for h in (0.05, 0.033))
    assert a == pytest.approx(b, abs=3e-4) and abs(a - m["pumped_fraction"]) > 3e-3        # the effect of collisions is ten times the mesh error


def test_flow_through_a_slit():
    """Strong flow, near the speed of sound: no collisions gives 1 by definition; delta = 20 into vacuum 1.535 (DSMC hard spheres, Sharipov & Kozak 2009).
    With the outer boundary at 10 slit widths ours is 1.511 (1.546 extrapolated to a large room, see the audit note)."""
    sys.path.insert(0, str(ROOT / "docs/research/reference_checks"))
    from audit_slit import flow
    assert flow(0, 1.0, 10, 0.3, D=24)[0] == pytest.approx(1, abs=2e-3)
    W, s = flow(20, 1.0, 10, 0.15, D=16)
    assert s["balance"] == pytest.approx(1, abs=5e-4) and W == pytest.approx(1.535, rel=0.025)


def test_heat_between_plates():
    """Temperature ratio 7, against Ambrus, Sharipov & Sofonea, arXiv 1909.11552 (Fig. 4): their Shakhov solution within 1 %, their DSMC with ab initio forces within 4 %."""
    sys.path.insert(0, str(ROOT / "docs/research/reference_checks"))
    from audit_plates import PUBLISHED, heat
    Q = heat(1.0, L=5.0, m=4, D=16, S=12)[0]
    assert Q == pytest.approx(PUBLISHED[1.0][1], rel=0.01) and Q == pytest.approx(PUBLISHED[1.0][0], rel=0.04)


def test_es_bgk_against_its_published_solution():
    """Same plates with the ES-BGK model: published 0.3144 (same figure), and nearer to DSMC (0.3097) than Shakhov."""
    sys.path.insert(0, str(ROOT / "docs/research/reference_checks"))
    from audit_plates import heat
    assert heat(1.0, L=5.0, m=4, D=16, S=12, es=True)[0] == pytest.approx(0.3144, rel=0.01)


def test_es_bgk_keeps_the_viscosity():
    """At 300 K everywhere heat conduction plays no part: ES-BGK, Shakhov and BGK with the same viscosity pump nearly the same."""
    geo = load_geometry(str(ROOT / "geometries/step.toml"))
    gas = {"gate1": {"n": 1e20, "T": 300.0}, "gate2": {"n": 5e19, "T": 300.0}}
    a, b = (dvm.solve(geo, 0.05, gas, D=24, accelerate=True, prandtl=p, es=p != 1) for p in (1.0, 2 / 3))
    assert b["balance"] == pytest.approx(1, abs=1e-4) and a["fractions"]["pumped"] == pytest.approx(b["fractions"]["pumped"], abs=2e-3)


@pytest.fixture
def published():
    """The comparisons with published solutions (docs/research/reference_checks/published, references in references.toml there)."""
    folder = str(ROOT / "docs/research/reference_checks/published")
    sys.path.insert(0, folder)
    yield
    sys.path.remove(folder)


def test_channel_without_collisions_is_exact(published):
    """Exact: share of the gas that gets through a plane channel as long as high, without collisions (Clausing's integral equation)."""
    from into_vacuum import exact, run
    assert exact(1.0) == pytest.approx(0.68438, abs=1e-5)
    assert run(1.0, 0, "BGK", m=8, L=10.0, D=48)["W"] == pytest.approx(exact(1.0), rel=1.5e-3)


def test_fields_between_two_reservoirs(published):
    """Kn 10, pressure and temperature differ: flow and whole fields against the Boltzmann equation and DSMC of hard spheres, Shakhov also against its own published solution (Boltzmann-SI 2026)."""
    from creep_channel import compare, run
    r = run("D5", 10, "Shakhov", m=8, D=48)
    assert r["flow"] == pytest.approx(0.0190452, rel=4e-3) and r["flow"] == pytest.approx(0.01912, rel=8e-3)
    for d in compare(r).values():
        assert d["n"][0] < 2e-3 and d["T"][0] < 1e-3 and d["ux"][0] < 0.025


def test_fields_in_a_cavity_with_a_moving_lid(published):
    """Delta 1: density, velocity and temperature against the Boltzmann equation of hard spheres (doi 10.5281/zenodo.25310432), rms in percent of the largest value (velocity: of the lid speed)."""
    from lid_cavity import compare, run
    r = run("d1", "BGK", m=16, D=24)
    d = compare(r, "d1")[0]["blocks"]
    assert r["error"] < 1e-6 and d["ux"][0] < 0.25 and d["uy"][0] < 0.2 and d["n"][0] < 1.0 and d["T"][0] < 4


def test_thermal_creep_between_boxes(published):
    """600 and 300 K at the same pressure, Kn 0.2: centre line against the Boltzmann equation (arXiv 1905.01385). Shakhov within 3 % for the speed; BGK is known to be too slow."""
    from box_channel_box import compare, run
    s, b = (compare(run(m, m=8, D=24)) for m in ("Shakhov", "BGK"))
    assert s["n Boltzmann"][0] < 0.2 and s["T Boltzmann"][0] < 0.2 and s["speed Boltzmann"][0] < 3
    assert -20 < b["speed Boltzmann"][2] < -12


@pytest.fixture
def second_round(published):
    folder = str(ROOT / "docs/research/reference_checks/published2")
    sys.path.insert(0, folder)
    yield
    sys.path.remove(folder)


def test_heat_from_a_hot_wall_in_a_closed_box(second_round):
    """Bottom 600 K, other walls 300 K, Kn 0.3, Maxwell molecules: heat flux up the centre line against DSMC (doi 10.1007/s00161-014-0371-8). BGK is known to carry too little heat."""
    from heated_cavity import compare, run
    s, b = (compare(run("030", m, m=20, D=24), "030")[2]["centre"] for m in ("Shakhov", "BGK"))
    assert s["rms"] < .5 and abs(s["mean"]) < 1 and -16 < b["mean"] < -12


def test_heat_between_plates_of_1200_and_300_K(second_round):
    """Kn 0.5, viscosity ~ T^0.722: heat, density and temperature against DSMC (arXiv 1910.09355), rms in percent. The hot plate as an open gate, once with ES-BGK and once with temperature groups."""
    from plates import compare
    from plates_groups import run
    for model, heat, T in (("ES-BGK", 2, 1), ("groups", 3.5, 3)):
        d = compare(run("4_05", model, m=16, D=24), "4_05")["dsmc"]
        assert abs(d["heat_percent"]) < heat and d["T"][0] < T and d["rho"][0] < 1


def test_dense_gas_becomes_navier_stokes():
    """Lid-driven cavity, Re 100, against the table of Marchi et al. 2009 (1024 x 1024 cells): slip and compression fall with the lid speed, and what is left without them is the error of the mesh.
    Too coarse to see a viscosity that is wrong by a few percent; tests/test_version1.py does."""
    script, r = ROOT / "docs/research/reference_checks/published2/continuum_cavity.py", {}
    runs = {U: subprocess.Popen([sys.executable, str(script), "100", str(U), "ES-BGK", "24", "24"], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True) for U in (0.2, 0.1)}
    for U, p in runs.items():
        out = p.communicate()[0]
        assert p.returncode == 0
        r[U] = json.loads(out)
    table = json.loads(script.with_suffix(".json").read_text())["100"]
    exact = np.array(table["u(1/2,y)"] + table["v(x,1/2)"])
    a, b = (np.array(r[U]["u"] + r[U]["v"]) for U in (0.2, 0.1))
    rms = lambda x: 100 * np.sqrt(((x - exact)**2).mean())
    assert rms(b) < 0.4 and rms(b) < 0.7 * rms(a)
    assert rms(2 * b - a) < 0.35
