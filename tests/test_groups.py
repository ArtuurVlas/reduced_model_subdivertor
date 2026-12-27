"""collisions/groups.py: temperature groups of one gas with collisions between every pair of groups."""
import shutil

import numpy as np
import pytest

if shutil.which("gcc") is None:
    pytest.skip("needs gcc", allow_module_level=True)
from collisions import dvm, groups
from collisions.gas import pair_rate, rate_d2, self_rate, speed_rate
from radiosity.constants import K_B, M_D2
from radiosity.geometry import box_geometry

GEO, KW = box_geometry(), dict(D=16)
COLD = {"gate1": {"n": 2e19, "T": 300.0}, "gate2": {"n": 1e19, "T": 300.0}}
MIX = {"gate1": [{"n": 2e19, "T": 300.0}, {"n": 1e18, "T": 20000.0}], "gate2": {"n": 1e19, "T": 300.0}}


def values(s):
    return np.array([*s["fractions"].values()])


def test_collisions_keep_number_momentum_and_energy():
    r = np.random.default_rng(1)
    n, u, T = 1e19 * r.random((5, 7)), 2000 * r.normal(size=(5, 7, 2)), 300 * 2.0 ** (np.arange(5)[:, None] + 0.4 * r.random((5, 7)))
    dev = 1e5 * r.normal(size=(5, 7, 3))
    loss, num, mom, sec, _ = groups.exchange(n, u, T, 2.0, dev, 1e9 * r.normal(size=(5, 7, 2)))
    e = 3 * groups.K_B * T / groups.M_D2 + (u**2).sum(2)
    np.testing.assert_allclose(num.sum(0), (loss * n).sum(0), rtol=1e-6)
    np.testing.assert_allclose(mom.sum(0), ((loss * n)[..., None] * u).sum(0), rtol=1e-6, atol=1e-6 * np.abs(mom).max())
    np.testing.assert_allclose(sec[..., [0, 2, 3]].sum((0, 2)), (loss * n * e).sum(0), rtol=1e-6)


def test_products_of_a_collision_against_sampled_collisions():
    """One hot, drifting, anisotropic group and a cold one: momentum, velocity variance and energy flux of the products as from isotropic scattering of sampled molecules."""
    r, N, k = np.random.default_rng(2), 2_000_000, groups.K_B / groups.M_D2
    T, u, dev = np.array([300.0, 2400.0]), np.array([[200.0, 0.0], [2500.0, 800.0]]), np.array([[0.0, 0, 0], [1.2e6, 5e5, -8e5]])
    cov = [np.array([[k * t + d[0], d[1], 0], [d[1], k * t + d[2], 0], [0, 0, k * t - d[0] - d[2]]]) for t, d in zip(T, dev)]
    a, b = (r.multivariate_normal([*v, 0], c, N) for v, c in zip(u, cov))
    part = r.random(N) < 0.2                    # hot group with a heat flux: a fifth of it moves faster along x
    b[:, 0] += 3000 * (part - 0.2)
    C = b - b.mean(0)
    T[1], heat = (C**2).mean() / k, np.array([[0.0, 0], (C[:, :2] * (C**2).sum(1)[:, None]).mean(0)])
    dev[1] = (C[:, 0]**2).mean() - k * T[1], (C[:, 0] * C[:, 1]).mean(), (C[:, 1]**2).mean() - k * T[1]
    e = r.normal(size=(N, 3))
    e *= (np.linalg.norm(a - b, axis=1) / np.linalg.norm(e, axis=1))[:, None]
    out = np.concatenate([(a + b + e) / 2, (a + b - e) / 2])
    n = np.array([[1e16], [1e16]])
    _, num, mom, sec, third = groups.exchange(n, u[:, None], T[:, None], 2.0, dev[:, None], heat[:, None])
    r1 = groups.self_rate(T[1:]) * 1e32         # without the collisions inside the hot group
    num[1] -= r1
    mom[1] -= r1 * u[1]
    third[1] -= r1 * (u[1] * ((u[1]**2).sum() + 5 * k * T[1]) + heat[1] / 3)
    sec[1] -= r1 * np.array([u[1, 0]**2 + k * T[1], u[1, 0] * u[1, 1], u[1, 1]**2 + k * T[1], k * T[1]])
    np.testing.assert_allclose(mom.sum(0)[0] / num.sum(), out.mean(0)[:2], rtol=3e-3)
    np.testing.assert_allclose(sec.sum(0)[0] / num.sum(), [(out[:, 0]**2).mean(), (out[:, 0] * out[:, 1]).mean(), (out[:, 1]**2).mean(), (out[:, 2]**2).mean()], rtol=1e-2)
    np.testing.assert_allclose(third.sum(0)[0] / num.sum(), (out[:, :2] * (out**2).sum(1)[:, None]).mean(0), rtol=6e-3)


def test_without_hot_gas_it_is_dvm():
    a, b = groups.solve(GEO, 0.05, COLD, tol=1e-5, **KW), dvm.solve(GEO, 0.05, COLD, rate=rate_d2, prandtl=2 / 3, es=True, accelerate=True, tol=1e-5, **KW)
    np.testing.assert_allclose(values(a), values(b), atol=1e-9)


def test_thin_gas_is_the_solution_without_collisions():
    thin = {"gate1": [{"n": 2e14, "T": 300.0}, {"n": 1e13, "T": 20000.0}], "gate2": {"n": 1e14, "T": 300.0}}
    a, b = groups.solve(GEO, 0.05, thin, **KW), dvm.solve(GEO, 0.05, thin, rate=0, S=28, **KW)
    np.testing.assert_allclose(values(a), values(b), atol=5e-4)


@pytest.fixture(scope="module")
def mix():
    return groups.solve(GEO, 0.05, MIX, tol=1e-6, **KW)


def test_particles_and_energy_are_conserved(mix):
    lost, given = mix["energy"]        # negative: a hot molecule that hits a cold one makes two fast ones, the hot groups take that energy along
    assert mix["balance"] == pytest.approx(1, abs=2e-4)
    assert abs(lost) > 0.1 and given == pytest.approx(lost, rel=1e-3)


def test_mesh_and_group_width_do_not_matter(mix):
    finer, narrow = groups.solve(GEO, 0.035, MIX, **KW), groups.solve(GEO, 0.05, MIX, ratio=2**0.5, **KW)
    np.testing.assert_allclose(values(finer), values(mix), atol=1e-3)
    np.testing.assert_allclose(values(narrow), values(mix), atol=2e-3)


def test_every_group_closes(mix):
    """in + made by collisions = lost by collisions + out, for every group that has gas"""
    gap = mix["group_balance"][mix["through"] > 1e-6 * mix["through"].sum()]
    assert len(gap) > 4 and np.abs(gap).max() < 1e-5 and mix["cut_off"].max() < 1e-3


def test_warns_when_a_group_does_not_close(monkeypatch):
    monkeypatch.setattr(groups, "GAP", 1e-12)
    with pytest.warns(UserWarning, match="balance does not close.*group 0"):
        groups.solve(GEO, 0.05, MIX, tol=1e-3, ratio=4.0, **KW)


def test_all_inflow_hot():
    """Nothing comes in cold: group 0 only holds what the walls send back."""
    s = groups.solve(GEO, 0.05, {"gate1": {"n": 2e19, "T": 1500.0, "V": (-500.0, -500.0, 0.0)}, "gate2": {"n": 1e19, "T": 1000.0}}, **KW)
    assert s["balance"] == pytest.approx(1, abs=2e-4) and s["energy"][1] == pytest.approx(s["energy"][0], rel=1e-3)
    assert s["cold"]["n"].min() > 0 and 300 < s["T"].mean() < 1500


def test_pair_rate_against_sampled_pairs():
    """Mean of g Q(g), weight g^2, over random pairs; and two halves of one gas collide about as often as the viscosity of that gas says."""
    rng = np.random.default_rng(3)
    for a, b, slip in ((300.0, 300.0, 0.0), (300.0, 2400.0, 3000.0), (300.0, 20000.0, 1000.0)):
        g = rng.normal(size=(1000000, 3)) * np.sqrt(K_B * (a + b) / M_D2) + [slip, 0, 0]
        g2 = (g**2).sum(1)
        assert float(pair_rate(np.array(a + b), np.array(slip**2))) == pytest.approx((g2 * speed_rate(np.sqrt(g2))).mean() / g2.mean(), rel=3e-3)
    for T in (300.0, 3000.0):
        assert 0.8 < float(pair_rate(np.array(2 * T), np.array(0.0))) / (2 * self_rate(T)) < 1


def test_dense_gas_with_only_hot_inflow_settles():
    """Extrapolating between the rounds from the start on made this fail."""
    s = groups.solve(GEO, 0.05, {"gate1": {"n": 2e20, "T": 1500.0, "V": (-500.0, -500.0, 0.0)}, "gate2": {"n": 2e20, "T": 1000.0}}, **KW)
    assert s["balance"] == pytest.approx(1, abs=1e-3)


def test_dense_gas_with_many_temperatures_settles_fast():
    """The number of cold molecules has to follow within a round what the hot ones do to them; else it creeps to its value over 40 rounds and more."""
    gas = {g: [{"n": 2e20 * (300 / T)**0.5, "T": T} for T in (300.0, 1000.0, 3000.0, 10000.0)] for g in ("gate1", "gate2")}
    s = groups.solve(GEO, 0.05, gas, tol=1e-3, ratio=4.0, D=12)
    assert s["balance"] == pytest.approx(1, abs=3e-3) and s["rounds"] < 25


def test_speeds_needed():
    """More for a wider range of temperatures and for a narrow beam; and enough: the pumped fraction does not move with twice as many."""
    assert dvm.speeds_needed(1.0, 1.0) == 8 < dvm.speeds_needed(1.0, 8.0) < dvm.speeds_needed(1.0, 60.0) < 30
    assert dvm.speeds_needed(1.0, 5.0, ((0.5, 2.4),)) > dvm.speeds_needed(1.0, 5.0)
    hot = {"gate1": {"n": 2e19, "T": 1500.0}, "gate2": {"n": 1e19, "T": 300.0}}
    a, b = (dvm.solve(GEO, 0.05, hot, S=S, accelerate=True, **KW) for S in (None, 32))
    np.testing.assert_allclose(values(a), values(b), atol=1e-4)


def test_error_of_ratios():
    """Exact for an error that falls with the square of the step, apart from the safety factor; more careful when it falls slower."""
    e = np.array([0.16, 0.04, 0.01])
    assert groups.error_of_ratios([0.12, 0.03]) == pytest.approx(e + 0.25 * e[-1])
    assert groups.error_of_ratios([0.03, 0.03])[-1] > 0.03


def test_number_of_groups_chosen_by_accuracy():
    s = [groups.solve_within(GEO, 0.05, MIX, accuracy=a, **KW) for a in (0.2, 0.005)]
    assert s[0]["ratio"] == 4 and s[1]["ratio"] < 4 and s[1]["group_error"] < 0.005
    fine = groups.solve(GEO, 0.05, MIX, ratio=2**0.5, **KW)
    for x in s:
        assert np.abs(np.array(values(x)) / values(fine) - 1).max() < x["group_error"]
    again = groups.solve_within(GEO, 0.05, MIX, accuracy=0.005, start=s[1], **KW)
    assert again["ratio"] == s[1]["ratio"] and again["rounds"] <= 5 and again["chosen"] is s[1]["chosen"]
    np.testing.assert_allclose(values(again), values(s[1]), atol=1e-4)


def test_groups_chosen_again_when_the_inflow_becomes_hot(monkeypatch):
    calls = []
    monkeypatch.setattr(groups, "choose", lambda *a, **k: calls.append(1) or [(dict(ratio=2.0), 0.01), (dict(ratio=4.0), 0.03)])
    s = groups.solve_within(GEO, 0.05, COLD, **KW)
    assert s["rounds"] == 1 and not calls and np.isnan(s["group_error"])         # no hot gas: no groups, no trials, no estimate
    s = groups.solve_within(GEO, 0.05, MIX, start=s, **KW)
    assert len(calls) == 1 and s["ratio"] == 2 and s["group_error"] == 0.01
    groups.solve_within(GEO, 0.05, {g: [{**x, "n": 1.2 * x["n"]} for x in (v if isinstance(v, list) else [v])] for g, v in MIX.items()}, start=s, **KW)
    assert len(calls) == 1
    groups.solve_within(GEO, 0.05, {g: [{**x, "n": 2 * x["n"]} for x in (v if isinstance(v, list) else [v])] for g, v in MIX.items()}, start=s, **KW)
    assert len(calls) == 2


def test_choice_kept_around_the_hot_limit_and_repeated_for_other_walls(monkeypatch):
    calls = []
    monkeypatch.setattr(groups, "choose", lambda *a, **k: calls.append(1) or [(dict(ratio=2.0), 0.01), (dict(ratio=4.0), 0.03)])
    gas = lambda T, trace=8000.0: {"gate1": [{"n": 2e19, "T": T}, {"n": 5e17, "T": trace}], "gate2": {"n": 1e19, "T": 300.0}}
    s = None
    for T in (415.0, 433.0, 415.0, 433.0):                                      # around 424 K, with hotter gas next to it
        s = groups.solve_within(GEO, 0.05, gas(T), start=s, **KW)
    assert len(calls) == 1
    groups.solve_within(GEO, 0.05, gas(415.0), start=s, T_wall=302.0, **KW)      # nearly the same walls
    assert len(calls) == 1
    groups.solve_within(GEO, 0.05, gas(415.0), start=s, T_wall=350.0, **KW)
    assert len(calls) == 2
    groups.solve_within(GEO, 0.05, gas(3000.0), start=s, **KW)                   # the highest temperature and the density are the same
    assert len(calls) == 3


@pytest.mark.parametrize("ratio", (2**0.5, 2.0, 4.0, 8.0))
def test_products_are_divided_gradually(ratio):
    """Two groups with nearly the same temperature, at a limit between groups: a little warmer or colder must not send all products to another group; nothing is lost."""
    def made(shift):
        T = np.array([[300.0], [300.0 * ratio**0.5 * (1 + shift)], [300.0 * ratio**0.5 * (1 + shift)], [300.0 * ratio**3]])
        n = np.array([[1e19], [1e19], [1e19], [1e17]])
        loss, num, *_ = groups.exchange(n, np.zeros((4, 1, 2)), T, ratio)
        assert num.sum() == pytest.approx((loss * n).sum(), rel=1e-12)
        return num[:, 0] / num.sum()
    assert np.abs(made(1e-3) - made(-1e-3)).max() < 0.01


def test_wider_groups_when_a_run_does_not_settle(monkeypatch):
    real = groups.solve
    def solve(*a, ratio, **k):
        if ratio < 2:
            raise RuntimeError("does not settle")
        return real(*a, ratio=ratio, **k)
    monkeypatch.setattr(groups, "solve", solve)
    monkeypatch.setattr(groups, "choose", lambda *a, **k: [(dict(ratio=2**0.5), 0.01), (dict(ratio=2.0), 0.03)])
    with pytest.warns(UserWarning, match="ratio 2.00 instead"):
        s = groups.solve_within(GEO, 0.05, MIX, **KW)
    assert s["ratio"] == 2 and s["group_error"] == 0.03


def test_once_more_from_nothing_when_a_start_fails(monkeypatch):
    real, starts = groups.solve, []
    def solve(*a, start=None, **k):
        starts.append(start is not None)
        if start is not None:
            raise RuntimeError("does not settle")
        return real(*a, **k)
    s = groups.solve_within(GEO, 0.05, COLD, **KW)
    monkeypatch.setattr(groups, "solve", solve)
    with pytest.warns(UserWarning, match="from nothing"):
        groups.solve_within(GEO, 0.05, COLD, start=s, **KW)
    assert starts == [True, False]


def test_one_limit_is_two_groups():
    np.testing.assert_allclose(groups.width(np.array([2.0])), [4.0, 4.0])
    s = groups.solve(GEO, 0.05, MIX, limits=np.array([2.0]), **KW)
    assert s["balance"] == pytest.approx(1, abs=2e-3)


def test_refined_width_follows_the_energy_passed_on(monkeypatch):
    """An eighth of the energy per ln(T): groups twice as wide in ln(T)."""
    from types import SimpleNamespace
    monkeypatch.setattr(groups, "pair_rate", lambda T, d2: np.ones_like(T))
    N = 12
    T = 300.0 * 2.0 ** np.arange(N)
    n = np.append(1.0, 1e-6 * np.where(np.arange(1, N) < 5, 1.0, 1 / 8) / T[1:])
    state = (n[:, None], np.zeros((N, 1, 2)), T[:, None])
    q = np.log(groups.width(groups.refined({"state": state, "limits": groups.limits_of(2.0, N), "mesh": SimpleNamespace(area=np.ones(1))})))
    assert q[1] == pytest.approx(np.log(2) / 2, rel=1e-3) and q[-1] == pytest.approx(np.log(2), rel=1e-3)


def test_cold_beam_is_hot_gas():
    """Its drift is as energetic as gas of 1450 K: it must not be mixed with the cold gas, as little as the same beam a bit warmer."""
    beam = lambda T: {"gate1": [{"n": 2e19, "T": 300.0}, {"n": 1e18, "T": T, "V": (0.0, -3000.0, 0.0)}], "gate2": {"n": 1e19, "T": 300.0}}
    a, b = (groups.solve(GEO, 0.05, beam(T), **KW) for T in (300.0, 430.0))
    assert len(a["groups"]) > 1
    np.testing.assert_allclose(values(a), values(b), atol=4e-3)


@pytest.mark.parametrize("ratio", groups.RATIOS)
def test_warm_dense_inflow_settles_with_narrow_groups(ratio):
    """Neighbouring groups get nearly the same temperature; products that jump from one to the other as a whole made this flicker for ever."""
    gas = {"gate1": [{"n": 9e19, "T": 300.0}, {"n": 5e19, "T": 900.0}], "gate2": [{"n": 9e19, "T": 300.0}, {"n": 7e19, "T": 500.0}]}
    s = groups.solve(GEO, 0.05, gas, ratio=ratio, D=12, tol=1e-3)
    assert s["balance"] == pytest.approx(1, abs=2e-3) and s["rounds"] < 20


def test_released_gas_in_the_trials(monkeypatch):
    """Given per panel of the fine mesh; the trials have other panels: the same amount per second, at the same surfaces."""
    P, seen = groups.build_mesh(GEO, 0.05)[0], []
    def solve(*a, mesh, released, **k):
        seen.append((mesh.panels, released))
        raise RuntimeError("enough")
    monkeypatch.setattr(groups, "solve", solve)
    free = np.where(P["label"] == "wall", 1e22 * (1 + P["p0"][:, 0]), 0.0)
    for given in (free, lambda panels: np.where(panels["label"] == "wall", 1e22 * (1 + panels["p0"][:, 0]), 0.0)):
        with pytest.warns(UserWarning, match="fails"):
            assert np.isnan([e for _, e in groups.choose(GEO, 0.05, MIX, 0.02, released=given)]).all()
    for rough, amount in seen:
        assert len(rough["length"]) < len(P["length"]) and (amount[rough["label"] != "wall"] == 0).all()
        assert (amount * rough["length"]).sum() == pytest.approx((free * P["length"]).sum())


def test_even_limits_are_the_ratio():
    a, b = groups.solve(GEO, 0.05, MIX, ratio=4.0, **KW), None
    b = groups.solve(GEO, 0.05, MIX, limits=a["limits"], **KW)
    np.testing.assert_allclose(values(b), values(a), atol=1e-12)
    c = groups.solve(GEO, 0.05, MIX, limits=a["limits"], start=b, **KW)
    assert c["rounds"] <= 5
    np.testing.assert_allclose(values(c), values(a), atol=1e-4)


WIDE = {g: [{"n": 3e19 * (300 / T)**0.5, "T": T} for T in (300.0, 1000.0, 3000.0)] for g in ("gate1", "gate2")}


def test_refined_groups():
    """Narrow where the energy is passed on, gradually wider elsewhere; far closer to narrow groups everywhere than even ones twice as wide."""
    even, fine = (groups.solve(GEO, 0.1, WIDE, ratio=q, tol=1e-3, D=12) for q in (2.0, 2**0.5))
    limits = groups.refined(even)
    q = np.log(groups.width(limits))
    assert q.min() == pytest.approx(np.log(2) / 2) and q.max() <= np.log(4) + 1e-9 and (q[1:] / q[:-1]).max() < 1.5 + 1e-9
    assert len(limits) < len(fine["limits"]) and limits[-1] > 3000 / 300 / 4
    s = groups.solve(GEO, 0.1, WIDE, limits=limits, tol=1e-3, D=12)
    off = lambda x: np.sqrt(np.average((x["n"] / fine["n"] - 1)**2, weights=fine["mesh"].area))
    assert off(s) < 0.3 * off(even) and s["balance"] == pytest.approx(1, abs=2e-3)


def test_refined_groups_are_chosen_when_narrow_ones_are_needed():
    error = {k["ratio"]: e for k, e in groups.choose(GEO, 0.05, WIDE, 1e-9)}         # nothing is good enough: all three
    assert set(error) == set(groups.RATIOS)
    options = groups.choose(GEO, 0.05, WIDE, 0.98 * error[2.0])
    assert "limits" in options[0][0] and options[1][0] == dict(ratio=2**0.5) and options[1][1] < options[0][1] < error[2.0]
    s = groups.solve_within(GEO, 0.05, WIDE, accuracy=0.98 * error[2.0], tol=1e-3, D=12)
    assert s["ratio"] is None and s["group_error"] == pytest.approx(options[0][1])
    again = groups.solve_within(GEO, 0.05, WIDE, accuracy=0.98 * error[2.0], tol=1e-3, D=12, start=s)
    assert again["rounds"] <= 5 and again["chosen"] is s["chosen"]
