"""run_collisions.py on a small case file."""
import shutil
from pathlib import Path

import numpy as np
import pytest

if shutil.which("gcc") is None:
    pytest.skip("needs gcc", allow_module_level=True)
import run_collisions

CASE = Path(__file__).resolve().parent.parent / "case_jt60sa.toml"
FAST = ["--directions", "12", "--speeds", "8"]


def _case(tmp_path, **change):
    text = CASE.read_text().replace("mesh_size = 0.007", "mesh_size = 0.03").replace('"geometries/', f'"{CASE.parent}/geometries/')
    for a, b in change.values():
        assert a in text
        text = text.replace(a, b)
    (tmp_path / "case.toml").write_text(text)
    return str(tmp_path / "case.toml")


def test_saved_result(tmp_path):
    d = run_collisions.main([_case(tmp_path), "--save", *FAST], root=tmp_path)
    r = np.load(d / "result.npz")
    assert len(r["n"]) == len(r["triangles"]) and (r["n"] > 0).all()
    assert r["gate1_flux"].sum() > 0
    assert (d / "fields.png").exists() and "fraction pumped" in (d / "summary.txt").read_text()


def test_the_model_can_be_chosen(tmp_path, capsys):
    pumped = {}
    for name in ("real", "eirene"):
        run_collisions.main([_case(tmp_path), "--collisions", name, *FAST])
        out = capsys.readouterr().out
        assert ("standard model" in out) == (name == "real")
        pumped[name] = float(next(x for x in out.splitlines() if x.startswith("fraction pumped")).split()[-1])
    assert pumped["real"] != pumped["eirene"]


def test_hot_walls_heat_the_gas(tmp_path, capsys):
    run_collisions.main([_case(tmp_path, wall=("T_wall = 300.0", "T_wall = 800.0")), *FAST])
    line = next(x for x in capsys.readouterr().out.splitlines() if x.startswith("mean temperature"))
    assert all(450 < float(x) < 800 for x in line.split()[-2:])
