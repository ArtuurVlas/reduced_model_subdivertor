"""Figures and the scripts' command line on any geometry."""
import functools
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
from show_moments import (gate_inflow, gate_seeds, plot_moments, streamlines, thin_nodes,
                          wall_flux)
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


@functools.cache
def _run(g, T_wall=300.0, mesh_size=0.05):
    geometry = None if g == "box" else load_geometry(GEO[g])
    r = run_model(mesh_size, 0.3, T_wall=T_wall, geometry=geometry)
    return r, moments_on_mesh(r)


def _nearest_panel(x, panels):
    """Label of the panel nearest to the point x and the distance to it [m]."""
    p0, e = panels["p0"], panels["p1"] - panels["p0"]
    t = np.clip(((x - p0) * e).sum(1) / (e * e).sum(1), 0, 1)
    d = np.linalg.norm(x - (p0 + t[:, None] * e), axis=1)
    return panels["label"][d.argmin()], d.min()


@pytest.mark.parametrize("g", ["box", "step", "jt60sa"])
def test_gate_inflow_matches_the_solver(g):
    r, _ = _run(g)
    gate, rate = gate_inflow(r)
    total = sum(r["inflow"].values())
    for name in r["gates"]:
        own = r["panels"]["label"][gate] == name
        assert rate[own].sum() == pytest.approx(r["inflow"][name] - r["leaving"][name], abs=0.02 * total)


def test_seeds_split_the_inflow_equally():
    r, _ = _run("step")
    gate, rate = gate_inflow(r)
    seeds, i = gate_seeds(r, 20)
    assert len(seeds) == 20
    assert (rate[np.searchsorted(gate, i)] > 0).all()
    for x, k in zip(seeds, i):
        _, d = _nearest_panel(x, {key: v[k:k + 1] for key, v in r["panels"].items()})
        assert d < 1e-12
    pos = np.clip(rate, 0, None)
    lab = r["panels"]["label"]
    for name in r["gates"]:
        share = 20 * pos[lab[gate] == name].sum() / pos.sum()
        assert abs((lab[i] == name).sum() - share) <= 1


def test_wall_flux_has_no_normal_part_on_the_walls():
    r, m = _run("step")
    nu = wall_flux(r, m)
    P = r["panels"]
    walls = 0
    for x, v, v0 in zip(m["nodes"], nu, m["nu"][:, :2]):
        p0, e = P["p0"], P["p1"] - P["p0"]
        t = np.clip(((x - p0) * e).sum(1) / (e * e).sum(1), 0, 1)
        k = np.flatnonzero((np.linalg.norm(x - (p0 + t[:, None] * e), axis=1) < 1e-9) & (P["label"] == "wall"))
        if len(k) == 0:
            np.testing.assert_array_equal(v, v0)          # inside the gas: untouched
            continue
        walls += 1
        for n in P["normal"][k]:
            assert abs(v @ n) < 1e-9 * np.linalg.norm(v0)
    assert walls > 0


@pytest.mark.parametrize("g", ["box", "step", "jt60sa"])
def test_streamlines_run_from_a_gate_to_the_pump_or_a_gate(g):
    r, m = _run(g, mesh_size=0.02 if g == "jt60sa" else 0.05)   # 0.05: only 2 panels on gate2
    seeds, _ = gate_seeds(r, 20)
    lines = streamlines(r, m, 20)
    assert len(lines) == 20
    for line, s in zip(lines, seeds):
        np.testing.assert_allclose(line[0], s)
        inside, on = inside_polygon(line, r["panels"], 1e-9)
        assert (inside | on).all()
        label, d = _nearest_panel(line[-1], r["panels"])
        assert label != "wall" and d < 0.25 * r["mesh_size"]


def test_streamlines_do_not_depend_on_T_wall():
    a = streamlines(*_run("step", 300.0))
    b = streamlines(*_run("step", 600.0))
    for la, lb in zip(a, b):
        assert la.shape == lb.shape
        np.testing.assert_allclose(la, lb, rtol=1e-9, atol=1e-12)


def _flow_artists(fig):
    """Quivers and line collections on the flow speed map."""
    ax = [a for a in fig.axes if "flow speed" in a.get_title()][0]
    return ([c for c in ax.collections if isinstance(c, matplotlib.quiver.Quiver)],
            [c for c in ax.collections if isinstance(c, matplotlib.collections.LineCollection)])


def test_plot_moments_streamlines():
    r, m = _run("step")
    arrows, lines = _flow_artists(plot_moments(r, m, flow="streamlines"))
    assert arrows == [] and len(lines) == 1
    for drawn, line in zip(lines[0].get_segments(), streamlines(r, m), strict=True):
        np.testing.assert_allclose(drawn, line)


@pytest.mark.parametrize("g", ["box", "step", "jt60sa"])
def test_plot_moments_arrows_at_the_nodes_sized_by_speed(g):
    r, m = _run(g)
    arrows, lines = _flow_artists(plot_moments(r, m))           # arrows by default
    assert lines == [] and len(arrows) == 1
    q = arrows[0]
    inside, _ = inside_polygon(m["nodes"], r["panels"], 1e-9)
    assert len(q.X) == inside.sum()                             # interior nodes, below the cap
    k = [np.flatnonzero((m["nodes"] == xy).all(1))[0] for xy in np.column_stack([q.X, q.Y])]
    np.testing.assert_array_equal(q.U, m["u"][k, 0])            # length ~ speed
    np.testing.assert_array_equal(q.V, m["u"][k, 1])


def test_plot_moments_both():
    r, m = _run("step")
    arrows, lines = _flow_artists(plot_moments(r, m, flow="both"))
    assert len(arrows) == 1 and len(lines) == 1


def test_plot_moments_unknown_flow():
    r, m = _run("step")
    with pytest.raises(ValueError, match="flow"):
        plot_moments(r, m, flow="vectors")


def test_thin_nodes_even_spread():
    r, m = _run("box")
    x = m["nodes"]
    np.testing.assert_array_equal(thin_nodes(x, len(x)), np.arange(len(x)))   # under the cap: all
    k = thin_nodes(x, 40)
    assert 20 <= len(k) <= 40 and len(set(k)) == len(k)
    d = np.linalg.norm(x[k][:, None] - x[k][None], axis=-1) + np.eye(len(k))
    gap = np.sqrt(0.25 / 40)                                   # box area / cap
    assert d.min() > 0.3 * gap                                 # no two kept nodes bunched


def test_scripts_accept_geometry():
    a = case_parser().parse_args(["--geometry", str(GEO["step"])])
    geometry = geometry_from_args(a)
    assert geometry["title"].startswith("step")
    assert set(gates_from_args(a, geometry)) == {"gate1", "gate2"}
    box = geometry_from_args(case_parser().parse_args([]))
    assert box["title"] == "box"
    assert set(gates_from_args(case_parser().parse_args([]), box)) == {"gate1", "gate2"}
