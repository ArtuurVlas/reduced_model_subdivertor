"""Wall and pump temperature per panel, from one number or one value per segment.

T_wall is either one temperature [K] for every wall and pump segment, or a dict
segment name -> temperature [K] naming exactly the non-gate segments of the panels
(panels["segment"]; panels without that field use their labels). Gate panels get their
gate's re-emission temperature T_gate (gatesource.gate_temperatures), NaN for a gate that
absorbs everything: its inflow is set by its Maxwellians, not by a temperature.
"""
import math
import numbers

import numpy as np


def _is_gate(panels):
    return np.char.startswith(panels["label"].astype(str), "gate")


def _segments(panels):
    return np.asarray(panels.get("segment", panels["label"])).astype(str)


def wall_segments(panels):
    """Names of the non-gate segments, in order of first appearance along the boundary."""
    return list(dict.fromkeys(_segments(panels)[~_is_gate(panels)].tolist()))


def _temperature(name, v):
    """v as a float [K]; ValueError naming `name` unless it is a finite number > 0."""
    if not isinstance(v, numbers.Real) or not (math.isfinite(v) and v > 0):
        raise ValueError(f"{name} must be a finite temperature > 0 [K], got {v!r}")
    return float(v)


def panel_temperatures(panels, T_wall, T_gate=None):
    """(T_seg, T_panel): T_seg dict segment -> T [K] for every wall segment; T_panel (N,)
    [K] per panel. Gate panels get T_gate[label] (dict gate label -> T), NaN when T_gate
    is None or does not name the gate. Raises ValueError for a missing or unknown segment
    or a temperature that is not finite and > 0."""
    names = wall_segments(panels)
    if isinstance(T_wall, dict):
        missing = [s for s in names if s not in T_wall]
        unknown = [s for s in T_wall if s not in names]
        if missing or unknown:
            raise ValueError(f"T_wall: missing segment(s) {missing}, unknown segment(s) "
                             f"{unknown}; the wall segments are {names}")
        T_seg = {s: _temperature(f"T_wall[{s!r}]", T_wall[s]) for s in names}
    else:
        t = _temperature("T_wall", T_wall)
        T_seg = {s: t for s in names}
    seg, gate = _segments(panels), _is_gate(panels)
    T_panel = np.full(len(seg), np.nan)
    for s, t in T_seg.items():
        T_panel[(seg == s) & ~gate] = t
    for g, t in (T_gate or {}).items():
        T_panel[panels["label"] == g] = t
    return T_seg, T_panel


def mean_wall_temperature(panels, T_panel):
    """Length-weighted mean temperature of the wall and pump panels [K]."""
    w = ~_is_gate(panels)
    return float(np.sum(panels["length"][w] * T_panel[w]) / panels["length"][w].sum())
