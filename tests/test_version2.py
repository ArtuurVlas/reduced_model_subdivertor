"""New in model version 2 (tag model-v2, docs/model-v2.md): the standard model with gas that comes in molecule by molecule, stored in data/model_v2.json. What version 1 could do is in test_version1.py.
Rules for the limit and for a change on purpose: see there. Make a file: python3 tests/test_version2.py <new file.json>"""
import json
import shutil
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

sys.path[:0] = [str(Path(__file__).resolve().parents[1]), str(Path(__file__).resolve().parent)]
if shutil.which("gcc") is None:
    pytest.skip("needs gcc", allow_module_level=True)
from collisions import model  # noqa: E402
from radiosity.constants import K_B, M_D2  # noqa: E402
from radiosity.geometry import load_geometry  # noqa: E402
from radiosity.mesh import build_mesh  # noqa: E402
from test_version1 import ROOT, gates  # noqa: E402

FILE, GEO = Path(__file__).parent / "data/model_v2.json", load_geometry(ROOT / "geometries/jt60sa_subdivertor.toml")
CASES = {"measured": dict(n=1e19), "measured, dense": dict(n=1e20), "measured, warm walls and partly absorbing gate": dict(n=1e19, T_wall=812.0, absorbance={"gate1": 0.5, "gate2": 1.0}, T_reflect={"gate1": 812.0}),
         "measured at gate 1 only": dict(n=1e19, only=["gate1"])}


def molecules(P, gate, strength, N=3000):
    """Three in four molecules at 300 K, spread over the gate; one in four at 5000 K, slanted and through the first third only."""
    rng, k = np.random.default_rng(7), np.flatnonzero(P["label"] == gate)
    e = P["p1"][k[0]] - P["p0"][k[0]]
    e /= np.hypot(*e)
    x = np.concatenate([P["p0"][k], P["p1"][k]])
    a, b, inward = x[(x @ e).argmin()], x[(x @ e).argmax()], P["normal"][k[0]]
    hot = np.arange(N) % 4 == 0
    s = np.sqrt(K_B * np.where(hot, 5000.0, 300.0) / M_D2)
    across, along, out = s * np.sqrt(-2 * np.log(1 - rng.random(N))), s * rng.normal(size=N) + np.where(hot, 3000.0, 0.0), s * rng.normal(size=N)
    return {"place": a + (rng.random(N) * np.where(hot, 1 / 3, 1.0))[:, None] * (b - a), "velocity": np.column_stack([across[:, None] * inward + along[:, None] * e, out]), "strength": np.full(N, strength / N)}


def run(name):
    kw = dict(CASES[name])
    n, only = kw.pop("n"), kw.pop("only", ["gate1", "gate2"])
    P = build_mesh(GEO, 0.04)[0]
    came = {g: molecules(P, g, n * 445.0 * P["length"][P["label"] == g].sum()) for g in only}           # 445 m/s: mean speed / 4 of D2 at 300 K
    s = model.solve(GEO, 0.04, gates(n), D=24, arriving=came, **kw)
    w = s["mesh"].area / s["mesh"].area.sum()
    return {**{k: float(v) for k, v in s["fractions"].items()}, "mean density": float(s["n"] @ w), "mean temperature": float((s["n"] * s["T"]) @ w / (s["n"] @ w)), "groups": len(s["groups"])}


@pytest.mark.parametrize("name", CASES)
def test_same_as_version_2(name):
    with warnings.catch_warnings(record=True) as said:
        warnings.simplefilter("always")
        old, new = json.loads(FILE.read_text())[name], run(name)
    assert not [w for w in said if "do not trust" in str(w.message)]
    assert old.keys() == new.keys()
    for k in old:
        assert new[k] == pytest.approx(old[k], rel=2e-5), k


if __name__ == "__main__":
    Path(sys.argv[1]).write_text(json.dumps({n: run(n) for n in CASES}, indent=1) + "\n")
