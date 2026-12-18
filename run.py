"""Run the model as described by the input file.

Usage:  python run.py [case.toml]
Reads the input file (default: case.toml) which outputs to make (0/1 switches) mesh, results, moments, compare, compare_moments.
By switching on save = 1, the switched-on outputs and the input file are saved in the results folder
"""
import argparse                         # read command line
import contextlib                       # saves terminal output to separate file 
import io                               # in-memory text file for terminal output
import math                             # math.isfinite
import sys                              # stops the run with a message naming the problem
import tomllib                          # read input file
from datetime import datetime           
from pathlib import Path                # handles paths

import matplotlib.pyplot as plt         # plotting
import numpy as np                      # numpy arrays and math

from compare import plot_moment_comparison, print_comparison, print_moment_comparison
from montecarlo.tpmc import run_tpmc
from radiosity.geometry import box_geometry, load_geometry, segment_names
from radiosity.mesh import build_mesh
from radiosity.moments import cell_average, moments, moments_on_mesh
from radiosity.solver import run_model
from show_mesh import plot_panels
from show_moments import FLOWS, plot_moments
from show_results import plot_results

HERE = Path(__file__).resolve().parent
OUTPUTS = ("mesh", "results", "moments", "compare", "compare_moments")   # made in this order
SWITCHES = OUTPUTS + ("save",)
MAXWELLIAN = ("n", "T", "V")
GATE_OPTIONAL = ("absorbance", "T_reflect")     


def _schema(geometry, with_geometry_key):
    """section: {key: kind}; one gate section per gate of the geometry."""
    model = {"mesh_size": "float", "zeta": "float", "T_wall": "temperature"}
    if with_geometry_key:                       
        model["geometry"] = "geometry"
    return {
        "run": {k: "switch" for k in SWITCHES},
        "model": model,
        **{g: {"maxwellians": "list"} for g in segment_names(geometry, "gate")},
        "montecarlo": {"particles": "int", "seed": "int", "grid": "int"},
    }


class CaseError(ValueError):
    """A problem in the input file."""


def _is_float(v):       # input file formatting check
    """int or float, but not bool."""
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def _is_int(v):         # input file formatting check
    return isinstance(v, int) and not isinstance(v, bool)


def _check_keys(where, have, want, errors):         # input file formatting check
    """Append 'where.key: missing / unknown key' for every difference to errors."""
    prefix = f"{where}." if where else ""
    errors.extend(f"{prefix}{k}: missing" for k in want if k not in have)
    errors.extend(f"{prefix}{k}: unknown key" for k in have if k not in want)


def _check_value(name, kind, v, errors, walls=()):          # input file formatting check
    """Type check of one value; returns it converted (float / int) or None if invalid.
    walls: the wall and pump segment names a T_wall table must have."""
    if kind == "switch":
        if _is_int(v) and v in (0, 1):
            return v
        errors.append(f"{name}: must be 0 or 1, got {v!r}")
    elif kind == "float":
        if _is_float(v) and math.isfinite(v):
            return float(v)
        errors.append(f"{name}: must be a finite number, got {v!r}")
    elif kind == "temperature":                       # one number, or a table per wall
        if _is_float(v):
            return _check_value(name, "float", v, errors)
        if isinstance(v, dict):
            problems = []
            _check_keys(name, v, walls, problems)
            T = {s: _check_value(f"{name}.{s}", "float", v[s], problems) for s in walls if s in v}
            errors.extend(problems)
            return None if problems else T
        errors.append(f"{name}: must be a number or a table "
                      f"{{ {' = .., '.join(walls)} = .. }} [K], got {v!r}")
    elif kind == "int":
        if _is_int(v):
            return v
        errors.append(f"{name}: must be an integer, got {v!r}")
    elif kind == "flow":
        if v in FLOWS:
            return v
        errors.append(f"{name}: must be one of {', '.join(map(repr, FLOWS))}, got {v!r}")
    elif kind == "geometry":                          # checked by _geometry
        return v
    elif kind == "list":
        if isinstance(v, list):
            return v
        errors.append(f"{name}: must be a list, got {v!r}")
    return None


def _maxwellian(name, m, errors):               # input file formatting check
    """One gate component {"n" [m^-3], "T" [K], "V" (3,) [m/s]} or None if invalid."""
    if not isinstance(m, dict):
        errors.append(f"{name}: must be {{ n = ..., T = ..., V = [..] }}, got {m!r}")
        return None
    problems = []
    _check_keys(name, m, MAXWELLIAN, problems)
    if problems:
        errors.extend(problems)
        return None
    n = _check_value(f"{name}.n", "float", m["n"], problems)
    T = _check_value(f"{name}.T", "float", m["T"], problems)
    V = m["V"]
    if not (isinstance(V, list) and len(V) == 3 and all(_is_float(x) and math.isfinite(x) for x in V)):
        problems.append(f"{name}.V: must be 3 finite numbers [V_x, V_y, V_z], got {V!r}")
    if n is not None and n < 0:
        problems.append(f"{name}.n: must be >= 0, got {n}")
    if T is not None and T <= 0:
        problems.append(f"{name}.T: must be > 0, got {T}")
    errors.extend(problems)
    return None if problems else {"n": n, "T": T, "V": np.array(V, dtype=float)}


def _geometry(raw, path):
    """The geometry named by [model] geometry (a path relative to the case file), or the
    box when the key is omitted. Raises CaseError for a bad geometry."""
    g = raw["model"].get("geometry") if isinstance(raw.get("model"), dict) else None
    if g is None:
        return box_geometry()
    if not isinstance(g, str):
        problem = f"model.geometry: must be a path (text), got {g!r}"
    elif not (path.parent / g).is_file():
        problem = f"model.geometry: file not found: {path.parent / g}"
    else:
        try:
            return load_geometry(path.parent / g)
        except ValueError as e:
            problem = f"model.geometry: {e}"
    raise CaseError(f"problems in {path}:\n  {problem}")


def load_case(path):
    """Read and check an input file; returns the case dict.

    Keys: "geometry" (load_geometry dict; the box when [model] geometry is omitted),
    "run" (switch name -> 0/1), "mesh_size" [m], "zeta" [-], "T_wall" [K] (float, or dict
    over the geometry's wall and pump segments),
    "gates" (label -> list of {"n" [m^-3], "T" [K], "V" (3,) [m/s]}, the input of
    run_model and run_tpmc), "absorbance" and "T_reflect" (gate -> float, only the gates
    that give them), "particles", "seed", "grid" (int), "flow" ([plots] flow, default
    "arrows"; see show_moments.plot_moments), "path" (the file read).
    Raises CaseError (a ValueError) listing every problem, each named as section.key.
    """
    path = Path(path)
    with open(path, "rb") as f:
        try:
            raw = tomllib.load(f)
        except tomllib.TOMLDecodeError as e:
            raise CaseError(f"{path}: not valid TOML: {e}") from None

    geometry = _geometry(raw, path)             # first: gates and walls depend on it
    schema = _schema(geometry, isinstance(raw.get("model"), dict) and "geometry" in raw["model"])
    gate_names = segment_names(geometry, "gate")
    for g in gate_names:                        # optional keys: checked only when present
        if isinstance(raw.get(g), dict):
            schema[g].update({k: "float" for k in GATE_OPTIONAL if k in raw[g]})
    if "plots" in raw:                          # optional section
        schema["plots"] = {"flow": "flow"}
    walls = segment_names(geometry, "wall", "pump")
    errors = []
    _check_keys("", raw, schema, errors)
    val = {}
    for section, keys in schema.items():
        if not isinstance(raw.get(section), dict):
            if section in raw:
                errors.append(f"{section}: must be a [{section}] section, got {raw[section]!r}")
            continue
        _check_keys(section, raw[section], keys, errors)
        for key, kind in keys.items():
            if key in raw[section]:
                val[section, key] = _check_value(f"{section}.{key}", kind, raw[section][key],
                                                 errors, walls)

    ranges = [("model", "mesh_size", lambda x: x > 0, "> 0"),
              ("model", "zeta", lambda x: 0 <= x <= 1, "between 0 and 1"),
              ("montecarlo", "particles", lambda x: x >= 20, ">= 20 (the Monte Carlo runs 20 batches)"),
              ("montecarlo", "grid", lambda x: x > 0, "> 0")]
    for g in gate_names:
        ranges += [(g, "absorbance", lambda x: 0 <= x <= 1, "between 0 and 1"),
                   (g, "T_reflect", lambda x: x > 0, "> 0")]
    for section, key, ok, text in ranges:
        x = val.get((section, key))
        if x is not None and not ok(x):
            errors.append(f"{section}.{key}: must be {text}, got {x}")

    T_wall = val.get(("model", "T_wall"))
    temps = T_wall if isinstance(T_wall, dict) else {} if T_wall is None else {"": T_wall}
    for s, t in temps.items():
        if t <= 0:
            errors.append(f"model.T_wall{'.' + s if s else ''}: must be > 0, got {t}")

    gates = {}
    for g in segment_names(geometry, "gate"):
        comps = val.get((g, "maxwellians")) or []
        gates[g] = [_maxwellian(f"{g}.maxwellians[{i}]", m, errors) for i, m in enumerate(comps)]
    if not errors and not any(c["n"] > 0 for comps in gates.values() for c in comps):
        errors.append("gates: no inflow (no Maxwellian with n > 0 at any gate)")
    absorbance, T_reflect = ({g: val[g, k] for g in gate_names if val.get((g, k)) is not None}
                             for k in GATE_OPTIONAL)
    for g, a in absorbance.items():
        inflow = any(c is not None and c["n"] > 0 for c in gates[g])
        if a < 1 and not inflow and g not in T_reflect:
            errors.append(f"{g}: absorbance < 1 needs T_reflect (no inflow to take T from)")
    if val.get(("model", "zeta")) == 0 and all(absorbance.get(g, 1.0) == 0 for g in gate_names):
        errors.append("no sink: zeta = 0 and every gate has absorbance 0")

    if errors:
        raise CaseError(f"problems in {path}:\n  " + "\n  ".join(errors))
    return {
        "geometry": geometry,
        "run": {k: val["run", k] for k in SWITCHES},
        "mesh_size": val["model", "mesh_size"], "zeta": val["model", "zeta"],
        "T_wall": val["model", "T_wall"], "gates": gates,
        "absorbance": absorbance, "T_reflect": T_reflect,
        "particles": val["montecarlo", "particles"], "seed": val["montecarlo", "seed"],
        "grid": val["montecarlo", "grid"], "flow": val.get(("plots", "flow"), "arrows"),
        "path": path,
    }


def describe(case):
    """Header text of a run: model inputs, each gate's Maxwellians, MC settings if used."""
    T = case["T_wall"]
    T_text = ", ".join(f"{s} {t:g} K" for s, t in T.items()) if isinstance(T, dict) else f"{T:g} K"
    g = case["geometry"]
    lines = [f"geometry {g['title']}" + (f" ({g['path']})" if g["path"] is not None else ""),
             f"mesh {case['mesh_size']:g} m, zeta {case['zeta']:g}, T_wall {T_text}"]
    for g, comps in case["gates"].items():
        if not comps:
            lines.append(f"{g}: no inflow (open gate)")
        for c in comps:
            lines.append(f"{g}: n {c['n']:g} m^-3, T {c['T']:g} K, V {c['V'].tolist()} m/s")
        a = case["absorbance"].get(g, 1.0)
        if a < 1:
            T_r = case["T_reflect"].get(g)
            lines.append(f"{g}: absorbance {a:g}" + ("" if T_r is None else f", re-emitted at {T_r:g} K"))
    on = case["run"]
    if on["compare"] or on["compare_moments"]:
        mc = f"Monte Carlo: {case['particles']} particles, seed {case['seed']}"
        if on["compare_moments"]:
            mc += f", {case['grid']} x {case['grid']} cells"
        lines.append(mc)
    return "\n".join(lines)


def print_fractions(r):
    """Inflow, pumped and leaving rates [1/(s m)] and fractions (as show_results.py)."""
    total = sum(r["inflow"].values())
    print(f"{'':10s}{'rate [1/(s m)]':>16s}{'fraction':>10s}")
    print(f"{'inflow':10s}{total:16.4e}{1.0:10.4f}")
    print(f"{'pumped':10s}{r['pumped']:16.4e}{r['pumped_fraction']:10.4f}")
    for g in r["leaving"]:
        print(f"{'out ' + g:10s}{r['leaving'][g]:16.4e}{r['leaving_fraction'][g]:10.4f}")


def mesh_figure(geometry, mesh_size):
    """Boundary panels and interior triangle mesh of the geometry (as show_mesh.py)."""
    panels, nodes, triangles, _ = build_mesh(geometry, mesh_size)
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.triplot(nodes[:, 0], nodes[:, 1], triangles, color="#d0d0d0", lw=0.6)
    plot_panels(panels, ax)
    ax.set_title(f"mesh size {mesh_size} m: {len(panels['length'])} panels, "
                 f"{len(triangles)} triangles")
    fig.tight_layout()
    return fig


def run_case(case):
    """Make every switched-on output of a load_case dict; print the tables.

    Returns a dict with "figures" (output name -> Figure, in the order of [run]) and,
    when computed: "det" (run_model result), "moments" (moments_on_mesh dict), "mc"
    (run_tpmc result), "cells" (cell_average dict). Never shows the figures.
    """
    on = {k for k in OUTPUTS if case["run"][k]}
    out = {"figures": {}}
    if not on:
        print("nothing switched on in [run]")
        return out
    print(describe(case))
    grid = case["grid"]
    if on - {"mesh"}:
        out["det"] = det = run_model(case["mesh_size"], case["zeta"], case["gates"],
                                     T_wall=case["T_wall"], geometry=case["geometry"],
                                     absorbance=case["absorbance"], T_reflect=case["T_reflect"])
        for g, a in det["absorbance"].items():
            if a < 1:
                print(f"{g}: re-emitted at {det['T_gate'][g]:.4g} K")
    if on & {"compare", "compare_moments"}:
        out["mc"] = mc = run_tpmc(det["panels"], case["zeta"], case["gates"],
                                  n_particles=case["particles"], seed=case["seed"],
                                  T_wall=case["T_wall"], absorbance=case["absorbance"],
                                  T_reflect=case["T_reflect"],
                                  grid=(grid, grid) if "compare_moments" in on else None)
    figs = out["figures"]
    for name in OUTPUTS:
        if name not in on:
            continue
        print(f"\n--- {name} ---")
        if name == "mesh":
            figs[name] = mesh_figure(case["geometry"], case["mesh_size"])
        elif name == "results":
            print(f"panels: {len(det['J'])}")
            print_fractions(det)
            figs[name] = plot_results(det)
        elif name == "moments":
            out["moments"] = m = moments_on_mesh(det)
            print(f"mesh nodes {len(m['nodes'])}")
            probe = case["geometry"]["probe"]
            if probe is not None:                       # the geometry's probe point
                c = moments(probe[None, :], det)
                u = c["u"][0]
                print(f"probe ({probe[0]:.4g}, {probe[1]:.4g}): n {c['n'][0]:.4e} m^-3, "
                      f"u ({u[0]:.1f}, {u[1]:.1f}, {u[2]:.1f}) m/s, "
                      f"T {c['T'][0]:.2f} K, p {c['p'][0]:.4e} Pa")
            figs[name] = plot_moments(det, m, flow=case["flow"])
        elif name == "compare":
            print_comparison(det, mc)
            figs[name] = plot_results(det, mc)
        elif name == "compare_moments":
            out["cells"] = cells = cell_average(det, grid, grid)
            print_moment_comparison(cells, mc["cells"])
            figs[name] = plot_moment_comparison(cells, mc["cells"])
    return out


def _now():
    """Current local time (a function, so tests can fix it)."""
    return datetime.now()


def new_results_dir(root):
    """Create and return root/results/YYYY-MM-DD_HHMMSS, or with _2, _3, ... appended
    if that folder already exists."""
    stamp = _now().strftime("%Y-%m-%d_%H%M%S")
    d, k = Path(root) / "results" / stamp, 1
    while d.exists():
        k += 1
        d = Path(root) / "results" / f"{stamp}_{k}"
    d.mkdir(parents=True)
    return d


class _Tee(io.TextIOBase):
    """Text stream writing to the screen and to a buffer at the same time."""

    def __init__(self, *streams):
        self.streams = streams

    def write(self, text):
        for s in self.streams:
            s.write(text)
        return len(text)


def main(argv=None, root=None):
    """Read the input file (argv[0], default case.toml next to this script) and run it.

    root: folder for results/ (default: next to this script). Returns the results
    folder when the file says save = 1, else None (figures are shown).
    """
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("case", nargs="?", default=HERE / "case.toml", help="input file")
    path = Path(ap.parse_args(argv).case)
    root = HERE if root is None else Path(root)
    case = load_case(path)                      # a bad file fails before anything is made
    text = path.read_bytes()                    # saved as read, even if edited during the run
    geo = case["geometry"]["path"]
    geo_text = None if geo is None else Path(geo).read_bytes()
    if not case["run"]["save"]:
        run_case(case)
        plt.show()
        return None

    buf = io.StringIO()
    with contextlib.redirect_stdout(_Tee(sys.stdout, buf)):
        out = run_case(case)
    d = new_results_dir(root)
    (d / "case.toml").write_bytes(text)
    if geo is not None:                         # Checks if geometry file is in the right folder
        try:                                    
            rel = Path(geo).resolve().relative_to(path.parent.resolve())
        except ValueError:                      
            rel = Path(Path(geo).name)
        (d / rel).parent.mkdir(parents=True, exist_ok=True)
        (d / rel).write_bytes(geo_text)
    (d / "summary.txt").write_text(buf.getvalue(), encoding="utf-8")
    for name, fig in out["figures"].items():
        fig.savefig(d / f"{name}.png", dpi=120)
        plt.close(fig)
    print(f"\nsaved to {d}")
    return d


if __name__ == "__main__":
    try:
        main()
    except CaseError as e:
        sys.exit(str(e))
