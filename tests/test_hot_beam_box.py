"""Collision models against stored particle simulation, without any source: hot beam into a box with cold gas, Maxwell molecules (docs/research/reference_checks/hot_beam_box.py)."""
import importlib.util
import shutil
from pathlib import Path

import numpy as np
import pytest

if shutil.which("gcc") is None:
    pytest.skip("needs gcc", allow_module_level=True)
spec = importlib.util.spec_from_file_location("hot_beam_box", Path(__file__).parents[1] / "docs/research/reference_checks/hot_beam_box.py")
box = importlib.util.module_from_spec(spec)
spec.loader.exec_module(box)


def errors(name, Kn, **kw):
    """rms in % of density, flow x, flow y, temperature; coarse: 168 triangles, 12 directions"""
    F, s = box.model(name, Kn, level=1, D=12, S=20, **kw)
    return box.difference(F, box.reference(Kn)[0]), s


@pytest.mark.parametrize("Kn", box.KNS)
def test_reference_is_symmetric_and_accurate(Kn):
    """The box is the same upside down; the stored statistical error must explain the difference."""
    ref, e = box.reference(Kn)
    up = ref[:, :, ::-1] * np.array([1, 1, -1, 1])[:, None, None]
    assert (box.difference(ref + e, ref) < 0.1).all()
    assert ((ref - up)**2).mean() < 2 * 1.5 * (e**2).mean()


@pytest.mark.parametrize("Kn, groups_error, one_gas", [(1.0, 1.0, 2.5), (0.3, 2.5, 4.0)])
def test_groups_are_closer_than_one_temperature(Kn, groups_error, one_gas):
    """Density and temperature. The limits are the known errors of the models with some room, not a wish."""
    few, s = errors("groups", Kn, limits=[2.8])
    one, _ = errors("ES-BGK", Kn)
    assert few[[0, 3]].max() < groups_error < one_gas < one[[0, 3]].min()
    assert np.nanmax(np.abs(s["group_balance"])) < 1e-3
