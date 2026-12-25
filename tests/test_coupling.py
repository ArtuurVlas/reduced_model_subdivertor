"""collisions/coupling.py: hand-over between EIRENE and the reduced models."""
import json

import numpy as np
import pytest

from collisions.coupling import crossing_moments, exit_table, match, maxwellian_from_flux, maxwellians_from_spectrum, read_surfaces, return_sources, returned
from radiosity.constants import K_B, M_D2
from radiosity.gatesource import inflow_per_length
from radiosity.geometry import box_geometry
from radiosity.solver import run_model

N = np.array([0.6, 0.8])


@pytest.mark.parametrize("V", [(0.0, 0.0), (900.0, 1200.0), (-300.0, -400.0), (500.0, -700.0)])
def test_moments_give_the_maxwellian_back(V):
    m = {"n": 2e19, "T": 700.0, "V": np.array([*V, 0.0])}
    flux, vn, E, along = crossing_moments([m], N)
    assert flux == pytest.approx(inflow_per_length(m, N), rel=1e-10)
    back = maxwellian_from_flux(flux, vn, E, N, along)
    assert back["n"] == pytest.approx(2e19, rel=1e-6) and back["T"] == pytest.approx(700, rel=1e-6)
    np.testing.assert_allclose(back["V"], m["V"], atol=1e-3)


def test_gas_at_rest_crosses_with_two_kT():
    _, vn, E, along = crossing_moments([{"n": 1e19, "T": 300.0}], N)
    assert E == pytest.approx(2 * K_B * 300) and along == 0
    assert vn == pytest.approx(np.sqrt(np.pi * K_B * 300 / (2 * M_D2)))


def test_first_hits_times_table_is_the_view_factor_model(tmp_path):
    rest = [{"n": 1e19, "T": 300.0, "V": np.zeros(3)}]
    m = run_model(0.05, 0.3, {"gate1": rest, "gate2": []}, geometry=box_geometry(), absorbance={"gate2": 0.5}, T_reflect={"gate2": 300.0})
    P = m["panels"]
    surfaces = [{"ILIM": i, "P1": [*(100 * P["p0"][i]), -1e20], "P2": [*(100 * P["p1"][i]), 1e20]} for i in range(len(P["p0"]))]
    (tmp_path / "s.json").write_text(json.dumps({"SURFACES": surfaces}))
    k = match(P, read_surfaces(tmp_path / "s.json", range(len(surfaces))))
    assert (k == np.arange(len(k))).all()
    outlets, T = exit_table(m, k)
    assert all(t.sum() == pytest.approx(1) for t in T.values())
    out = dict(zip(outlets, returned(T, dict(enumerate(m["Y"]))) / m["Y"].sum()))
    assert out["pump"] == pytest.approx(m["pumped_fraction"], abs=1e-10)
    for g, f in m["leaving_fraction"].items():
        assert out[g] == pytest.approx(f, abs=1e-10)


def test_spectrum_keeps_flux_speed_and_energy():
    edges = np.concatenate([[0], np.geomspace(1e-3, 10, 60)]) * 1.602176634e-19
    x = lambda T: edges / (K_B * T)
    gas = lambda flux, T: -np.diff((1 + x(T)) * np.exp(-x(T))) * flux           # at rest
    spectrum = gas(3e22, 300.0) + gas(1e22, 3000.0)
    rest = maxwellians_from_spectrum(edges, spectrum, N)
    flux, _, E, _ = crossing_moments(rest, N)
    assert flux == pytest.approx(4e22, rel=1e-3) and E == pytest.approx(2 * K_B * (0.75 * 300 + 0.25 * 3000), rel=0.01)
    vn = 1.1 * crossing_moments(rest, N)[1]
    moved = crossing_moments(maxwellians_from_spectrum(edges, spectrum, N, vn, 200.0), N)
    assert moved[0] == pytest.approx(flux, rel=1e-6) and moved[1] == pytest.approx(vn, rel=1e-6)
    assert moved[2] == pytest.approx(E, rel=1e-6) and moved[3] == pytest.approx(200.0, rel=1e-6)


def test_spectrum_with_measured_energy():
    """One molecule in 200 is very hot and carries most of the energy: kept exactly when the energy is given."""
    edges = np.concatenate([[0], np.geomspace(1e-3, 1e4, 60)]) * 1.602176634e-19
    gas = lambda flux, T: -np.diff((1 + edges / (K_B * T)) * np.exp(-edges / (K_B * T))) * flux
    heat = lambda flux, T: -np.diff((1 + edges / (K_B * T) + (edges / (K_B * T))**2 / 2) * np.exp(-edges / (K_B * T))) * flux * 2 * K_B * T
    E = 2 * K_B * (0.995 * 300 + 0.005 * 300000)
    parts = maxwellians_from_spectrum(edges, gas(0.995e22, 300.0) + gas(0.005e22, 300000.0), N, T=np.geomspace(150, 600000, 24), energy=heat(0.995e22, 300.0) + heat(0.005e22, 300000.0))
    flux, _, got, _ = crossing_moments(parts, N)
    assert flux == pytest.approx(1e22, rel=1e-6) and got == pytest.approx(E, rel=1e-5)
    with pytest.raises(ValueError, match="outside"):
        maxwellians_from_spectrum(edges, gas(1e22, 300.0), N, T=np.array([400.0, 800.0]), energy=heat(1e22, 300.0))


def test_gas_released_at_the_walls_leaves_as_the_table_says():
    dvm = pytest.importorskip("collisions.dvm")
    gates = {"gate1": [], "gate2": []}
    seed = [{"n": 1e19, "T": 300.0, "V": np.zeros(3)}]
    kw = dict(absorbance={"gate2": 0.5}, T_reflect={"gate2": 300.0})
    m = run_model(0.05, 0.3, {"gate1": seed, "gate2": []}, geometry=box_geometry(), **kw)
    P = m["panels"]
    flux = np.where(P["label"] == "wall", 1e22 * (1 + np.arange(len(P["p0"])) % 3), 0.0)
    outlets, T = exit_table(m, np.arange(len(flux)))
    hits = flux * P["length"]                                    # walls capture nothing
    want = returned(T, dict(enumerate(hits))) / hits.sum()
    s = dvm.solve(box_geometry(), 0.05, gates, rate=0, D=96, released=flux, **kw)
    assert s["balance"] == pytest.approx(1, abs=1e-3) and s["inflow"] == pytest.approx((flux * P["length"]).sum())
    np.testing.assert_allclose([s["fractions"]["pumped"], s["fractions"]["gate1"], s["fractions"]["gate2"]], want, atol=3e-3)
    dense = dvm.solve(box_geometry(), 0.05, gates, D=16, S=12, released=10 * flux, accelerate=True, **kw)
    assert dense["balance"] == pytest.approx(1, abs=1e-5) and abs(dense["fractions"]["pumped"] - want[0]) > 0.01


@pytest.mark.parametrize("pieces", [1, 2, 8])
def test_return_sources_gives_the_maxwellian_back_on_every_piece(pieces):
    # a gate of 8 panels along x, twice as much gas on every next panel; the gas drifts out of the gate (+y) and along it
    from types import SimpleNamespace
    x, n, T, V = np.linspace(0, 0.8, 9), 1e19 * 2.0**np.arange(8), 500.0, np.array([150.0, 300.0])
    P = {"p0": np.stack([x[:-1], 0 * x[1:]], 1), "p1": np.stack([x[1:], 0 * x[1:]], 1), "length": np.diff(x)}
    phi, c = (np.arange(400) + 0.5) * 2 * np.pi / 400, (np.arange(300) + 0.5) * 20.0
    v2 = 2 * K_B * T / M_D2
    vx, vy = np.cos(phi)[:, None] * c, np.sin(phi)[:, None] * c
    f = np.clip(vy, 0, None) * np.exp(-((vx - V[0])**2 + (vy - V[1])**2) / v2) / (np.pi * v2) * c * 20.0 * 2 * np.pi / 400
    flux = n[:, None, None] * P["length"][:, None, None] * f
    energy = np.broadcast_to(0.5 * M_D2 * c**2 + 0.5 * K_B * T, flux.shape) * (1 + 0 * flux)
    result = {"mesh": SimpleNamespace(panels=P), "gates": {"gate1": {"panels": np.arange(8), "angle": phi, "speed": c, "flux": flux, "energy": energy}}}
    out = return_sources(result, pieces)["gate1"]
    assert len(out) == pieces and sum(m["flux"] for m in out) == pytest.approx(flux.sum())
    for m, part in zip(out, np.array_split(np.arange(8), pieces)):
        assert m["n"] == pytest.approx(n[part].mean(), rel=2e-3) and m["T"] == pytest.approx(T, rel=2e-3)
        assert m["V"][:2] == pytest.approx(V, abs=2)
        assert m["p0"] == pytest.approx(P["p0"][part[0]]) and m["p1"] == pytest.approx(P["p1"][part[-1]])


def test_too_slow_gas_warns():
    with pytest.warns(UserWarning, match="drift"):
        maxwellian_from_flux(1e22, 10.0, 2 * K_B * 300, N)


def test_table_with_expected_hits_is_exact_for_whole_walls():
    rest = [{"n": 1e19, "T": 300.0, "V": np.zeros(3)}]
    m = run_model(0.05, 0.3, {"gate1": rest, "gate2": []}, geometry=box_geometry(), absorbance={"gate2": 0.5}, T_reflect={"gate2": 300.0})
    k = np.unique(m["panels"]["label"], return_inverse=True)[1]        # one number for a whole wall: hits within it far from even
    hits = {i: m["Y"][k == i].sum() for i in range(k.max() + 1)}
    outlets, T = exit_table(m, k, m["Y"])
    assert dict(zip(outlets, returned(T, hits) / m["Y"].sum()))["pump"] == pytest.approx(m["pumped_fraction"], abs=1e-6)
    assert all(t.sum() == pytest.approx(1) for t in T.values())
