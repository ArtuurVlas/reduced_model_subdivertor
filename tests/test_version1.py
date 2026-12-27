"""The answers of model version 1 (tag model-v1, docs/model-v1.md), stored in data/model_v1.json: does a later change move them?
A change on purpose (better physics) may: then say so in the note of that change and store a new version next to this one, do not overwrite it.
The limit (2e-5) is for this machine, where the answers repeat to 1e-12; another gmsh or processor may need more.
Make a file: python3 tests/test_version1.py <new file.json>"""
import json
import shutil
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
if shutil.which("gcc") is None:
    pytest.skip("needs gcc", allow_module_level=True)
from collisions import atoms, model  # noqa: E402
from radiosity.geometry import load_geometry  # noqa: E402

FILE = Path(__file__).parent / "data/model_v1.json"
V = np.array([600.0, -600.0, 300.0])


def gates(n, hot=0.0, T=2e4):
    """n [1/m^3] at 500 K through gate 1 and at 300 K through gate 2, with a share hot of the density at T [K]."""
    return {"gate1": [{"n": (1 - hot) * n, "T": 500.0, "V": V}, {"n": hot * n, "T": T}][:2 if hot else 1], "gate2": [{"n": 2 * n, "T": 300.0}]}


CASES = {"thin, none": dict(collisions="none", gates=gates(1e18)), "eirene": dict(collisions="eirene", gates=gates(1e19)), "standard, thin": dict(gates=gates(1e18)), "standard, cold": dict(gates=gates(1e19)),
         "standard, dense": dict(gates=gates(1e20)), "standard, hot": dict(gates=gates(1e19, .02)), "standard, dense and hot": dict(gates=gates(5e19, .02)),
         "standard, warm walls": dict(gates=gates(1e19), T_wall=812.0), "standard, partly absorbing gate": dict(gates=gates(1e19, .02), absorbance={"gate1": 0.5, "gate2": 1.0}, T_reflect={"gate1": 300.0}),
         "standard, gas set free at the walls": dict(gates=gates(1e19), released=lambda P: np.where(P["label"] == "wall", 1e21, 0.0))}


def run(name):
    kw = dict(CASES[name])
    g = kw.pop("gates")
    s = model.solve(load_geometry(ROOT / "geometries/jt60sa_subdivertor.toml"), 0.04, g, D=24, **kw)
    w = s["mesh"].area / s["mesh"].area.sum()
    return {**{k: float(v) for k, v in s["fractions"].items()}, "mean density": float(s["n"] @ w), "mean temperature": float((s["n"] * s["T"]) @ w / (s["n"] @ w))}


def run_atoms(collisions):
    s = atoms.solve(load_geometry(ROOT / "geometries/jt60sa_subdivertor.toml"), 0.04, gates(1e19), atoms={"gate1": {"n": 1e18, "T": 2e4}}, collisions=collisions, reflection=atoms.Reflection(fixed=(0.3, 0.5)), D=24)
    return {k: float(v) for k, v in s["fractions"].items()}


ATOMS = {"atoms": lambda: run_atoms("eirene"), "atoms, standard": lambda: run_atoms("real")}


@pytest.mark.parametrize("name", [*CASES, *ATOMS])
def test_same_as_version_1(name):
    with warnings.catch_warnings(record=True) as said:
        warnings.simplefilter("always")
        old, new = json.loads(FILE.read_text())[name], ATOMS[name]() if name in ATOMS else run(name)
    assert not [w for w in said if "do not trust" in str(w.message)]
    assert old.keys() == new.keys()
    for k in old:
        assert new[k] == pytest.approx(old[k], rel=2e-5), k


if __name__ == "__main__":
    Path(sys.argv[1]).write_text(json.dumps({**{n: run(n) for n in CASES}, **{n: f() for n, f in ATOMS.items()}}, indent=1) + "\n")
