"""dvm.py against published numbers and in another geometry: guards against a model that is only right for the JT-60SA sub-divertor."""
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
