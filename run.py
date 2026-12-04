"""Run the model as described by one input file.

Usage:  python run.py [case.toml]
Reads the input file (default: case.toml next to this script): which outputs to make
(0/1 switches), mesh size, pump zeta, wall temperature, the Maxwellians at each gate and
the Monte Carlo settings. Every key must be present; a missing, unknown or invalid key
stops the run with a message naming it (e.g. "model.zeta").
"""
import tomllib
from pathlib import Path

import numpy as np

SWITCHES = ("mesh", "results", "moments", "compare", "compare_moments", "save")
GATES = ("gate1", "gate2")
SCHEMA = {  # section: {key: kind}
    "run": {k: "switch" for k in SWITCHES},
    "model": {"mesh_size": "float", "zeta": "float", "T_wall": "float"},
    **{g: {"maxwellians": "list"} for g in GATES},
    "montecarlo": {"particles": "int", "seed": "int", "grid": "int"},
}
MAXWELLIAN = ("n", "T", "V")


def _is_float(v):
    """int or float, but not bool (bool is a subclass of int in Python)."""
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def _is_int(v):
    return isinstance(v, int) and not isinstance(v, bool)


def _check_keys(where, have, want, errors):
    """Append 'where.key: missing / unknown key' for every difference to errors."""
    prefix = f"{where}." if where else ""
    errors += [f"{prefix}{k}: missing" for k in want if k not in have]
    errors += [f"{prefix}{k}: unknown key" for k in have if k not in want]


def _check_value(name, kind, v, errors):
    """Type check of one value; returns it converted (float / int) or None if invalid."""
    if kind == "switch":
        if _is_int(v) and v in (0, 1):
            return v
        errors.append(f"{name}: must be 0 or 1, got {v!r}")
    elif kind == "float":
        if _is_float(v):
            return float(v)
        errors.append(f"{name}: must be a number, got {v!r}")
    elif kind == "int":
        if _is_int(v):
            return v
        errors.append(f"{name}: must be an integer, got {v!r}")
    elif kind == "list":
        if isinstance(v, list):
            return v
        errors.append(f"{name}: must be a list, got {v!r}")
    return None


def _maxwellian(name, m, errors):
    """One gate component {"n" [m^-3], "T" [K], "V" (3,) [m/s]} or None if invalid."""
    if not isinstance(m, dict):
        errors.append(f"{name}: must be {{ n = ..., T = ..., V = [..] }}, got {m!r}")
        return None
    n_err = len(errors)
    _check_keys(name, m, MAXWELLIAN, errors)
    if len(errors) > n_err:
        return None
    n = _check_value(f"{name}.n", "float", m["n"], errors)
    T = _check_value(f"{name}.T", "float", m["T"], errors)
    V = m["V"]
    if not (isinstance(V, list) and len(V) == 3 and all(_is_float(x) for x in V)):
        errors.append(f"{name}.V: must be 3 numbers [V_x, V_y, V_z], got {V!r}")
        V = None
    if n is not None and n < 0:
        errors.append(f"{name}.n: must be >= 0, got {n}")
    if T is not None and T <= 0:
        errors.append(f"{name}.T: must be > 0, got {T}")
    if len(errors) > n_err:
        return None
    return {"n": n, "T": T, "V": np.array(V, dtype=float)}


def load_case(path):
    """Read and check an input file; returns the case dict.

    Keys: "run" (switch name -> 0/1), "mesh_size" [m], "zeta" [-], "T_wall" [K],
    "gates" (label -> list of {"n" [m^-3], "T" [K], "V" (3,) [m/s]}, the input of
    run_model and run_tpmc), "particles", "seed", "grid" (int), "path" (the file read).
    Raises ValueError listing every problem, each named as section.key.
    """
    path = Path(path)
    with open(path, "rb") as f:
        raw = tomllib.load(f)

    errors = []
    _check_keys("", raw, SCHEMA, errors)
    val = {}
    for section, keys in SCHEMA.items():
        if not isinstance(raw.get(section), dict):
            continue
        _check_keys(section, raw[section], keys, errors)
        for key, kind in keys.items():
            if key in raw[section]:
                val[section, key] = _check_value(f"{section}.{key}", kind, raw[section][key], errors)

    ranges = [("model", "mesh_size", lambda x: x > 0, "> 0"),
              ("model", "zeta", lambda x: 0 <= x <= 1, "between 0 and 1"),
              ("model", "T_wall", lambda x: x > 0, "> 0"),
              ("montecarlo", "particles", lambda x: x > 0, "> 0"),
              ("montecarlo", "grid", lambda x: x > 0, "> 0")]
    for section, key, ok, text in ranges:
        x = val.get((section, key))
        if x is not None and not ok(x):
            errors.append(f"{section}.{key}: must be {text}, got {x}")

    gates = {}
    for g in GATES:
        comps = val.get((g, "maxwellians")) or []
        gates[g] = [_maxwellian(f"{g}.maxwellians[{i}]", m, errors) for i, m in enumerate(comps)]
    if not errors and not any(c["n"] > 0 for comps in gates.values() for c in comps):
        errors.append("gates: no inflow (no Maxwellian with n > 0 at any gate)")

    if errors:
        raise ValueError(f"problems in {path}:\n  " + "\n  ".join(errors))
    return {
        "run": {k: val["run", k] for k in SWITCHES},
        "mesh_size": val["model", "mesh_size"], "zeta": val["model", "zeta"],
        "T_wall": val["model", "T_wall"], "gates": gates,
        "particles": val["montecarlo", "particles"], "seed": val["montecarlo", "seed"],
        "grid": val["montecarlo", "grid"], "path": path,
    }
