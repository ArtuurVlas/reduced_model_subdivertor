"""Figures and the scripts' command line on any geometry."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest

from montecarlo.tpmc import run_tpmc
from radiosity.geometry import load_geometry
from radiosity.moments import moments_on_mesh
from radiosity.solver import run_model
from radiosity.visibility import inside_polygon
from show_moments import plot_moments
from show_results import case_parser, gates_from_args, geometry_from_args, plot_results

ROOT = Path(__file__).resolve().parents[1]
GEO = {"step": ROOT / "geometries/step.toml", "jt60sa": ROOT / "geometries/jt60sa_subdivertor.toml"}


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


def _segment_axes(fig):
    return [ax for ax in fig.axes if ax.get_xlabel() == "distance along the segment [m]"]


@pytest.mark.parametrize("g, n_seg", [("step", 5), ("jt60sa", 6)])
@pytest.mark.parametrize("with_mc", [False, True], ids=["det", "mc"])
def test_plot_results_one_axis_per_segment(g, n_seg, with_mc):
    r = run_model(0.05, 0.3, geometry=load_geometry(GEO[g]))
    mc = run_tpmc(r["panels"], 0.3, n_particles=200, n_batches=20, seed=1) if with_mc else None
    fig = plot_results(r, mc)
    seg = _segment_axes(fig)
    assert sorted(ax.get_title().split()[0] for ax in seg) == sorted(set(r["panels"]["segment"]))
    assert len(seg) == n_seg
    maps = [ax for ax in fig.axes if "flux" in ax.get_title() and ax not in seg]
    assert len(maps) == 2


def test_plot_results_box_keeps_four_walls_and_gates():
    fig = plot_results(run_model(0.05))
    assert sorted(ax.get_title().split()[0] for ax in _segment_axes(fig)) == \
        ["gate1", "gate2", "left", "pump", "right", "top"]


def test_plot_moments_polygon():
    r = run_model(0.05, 0.3, geometry=load_geometry(GEO["step"]))
    fig = plot_moments(r, moments_on_mesh(r))
    arrows = [c for ax in fig.axes for c in ax.collections if isinstance(c, matplotlib.quiver.Quiver)]
    assert len(arrows) == 1
    xy = np.column_stack([arrows[0].X, arrows[0].Y])
    inside, _ = inside_polygon(xy, r["panels"])
    assert len(xy) > 0 and inside.all()
    assert len(xy) == 75                 # 10 x 10 grid over the bounding box minus the cut-out quarter


def test_scripts_accept_geometry():
    a = case_parser().parse_args(["--geometry", str(GEO["step"])])
    geometry = geometry_from_args(a)
    assert geometry["title"].startswith("step")
    assert set(gates_from_args(a, geometry)) == {"gate1", "gate2"}
    box = geometry_from_args(case_parser().parse_args([]))
    assert box["title"] == "box"
    assert set(gates_from_args(case_parser().parse_args([]), box)) == {"gate1", "gate2"}
