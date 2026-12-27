"""All published benchmarks (published/, published2/) with all collision models on a coarse and a fine mesh, one overview: run it before and after a change of the model.

  python3 docs/research/reference_checks/benchmarks.py [--jobs 2] [--only plates shock ...] [--models Shakhov ES-BGK ...] [--save new.jsonl] [--against old.jsonl] [--read results.jsonl]

Every cell: difference from the published value on the fine mesh in %, in brackets how much it changed from the coarse to the fine mesh (percentage points): our own numerical error is below that.
Signed: one number (flow, heat, force, peak). "rms": root mean square over the published points, in % of the spread or the largest value (see the script of the case).
Class NS: Navier-Stokes, the limit for a dense gas; what is left at Kn 0.0009 is mostly slip (it falls with Kn, see continuum_cavity.py). Class A: exact. B: accurate solution of the same model equation, tests the solver, only that model can agree. C: Boltzmann equation, DSMC or measurement, tests the physics.
"ref" is the accuracy of the published value itself in %, as stated or as the distance between two independent groups or methods (see references.toml, references2.toml, and the two reports).
--against: a run saved earlier (default: published2/results/overview.jsonl): cells that moved by more than 0.1 are marked with the old value (the runs repeat exactly, so this can be sharper than the numerical error).
Runs that worked before and now fail, or are missing although they were asked for, are listed and counted, and the exit code is then 1 (otherwise 0, also when cells moved). Nothing is tuned here: a case that gets worse counts as much as one that gets better.
All cases together take about 65 minutes of one core (every run uses one thread; --jobs runs several at a time)."""
import argparse
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MODELS = ("BGK", "Shakhov", "ES-BGK", "groups", "EIRENE")          # groups: temperature groups, ES-BGK in the cold one, only where there is hot gas (elsewhere the same as ES-BGK); EIRENE: BGK with EIRENE's rate: constant, 1.37 times that of real D2 at 300 K; hot bar and hot bottom: raised by its factor at the real temperature
EXTRA = ("groups Shakhov",)                                          # only when asked for with --models: Shakhov in the cold group (docs/research/2026-12-27-groups-with-shakhov.md)
GROUPS = ("groups", *EXTRA)
ONE, THREE = ("BGK",), ("BGK", "Shakhov", "ES-BGK", "EIRENE")
ALL = (*MODELS, *EXTRA)
CASES = []


def case(name, label, cls, ref, script, args, meshes, values, models=THREE, timeout=1500):
    """script: a path, or script(model); args(model, mesh) -> arguments; values(result) -> {quantity: difference in %}"""
    CASES.append(dict(name=name, label=label, cls=cls, ref=ref, script=script, args=args, meshes=meshes, values=values, models=models, timeout=timeout))


def old(*before, D=48, turned=False):
    """Arguments of the scripts in published/: ... model mesh D S and for EIRENE the factor on the rarefaction."""
    def f(model, m):
        e = model == "EIRENE"
        tail = ["-", *(["1.37", "eirene"] if turned else ["eirene", "1.37"])] if e else []
        return [*before, "BGK" if e else model, m, D, *tail]
    return f


def new(*before, D=48, extra=()):
    return lambda model, m: [*before, "BGK" if model == "EIRENE" else model, m, D, "-", *extra, *(["eirene"] if model == "EIRENE" else [])]


percent = lambda a, b: 100 * (a / b - 1)

for l in (1, 10):
    case("open", f"channel l/h {l} without collisions", "A", 0.0, "published/into_vacuum.py", lambda model, m, l=l: [l, 0, model, m, 10, 96], (4, 8), lambda r: {"flow": percent(r["W"], r["published"])}, ONE)
for d in (1, 10):
    case("long", f"long channel, delta {d}, BGK", "B", 0.01, "published/long_channel.py", lambda model, m, d=d: [d, model, m, 20, 48], (8, 16), lambda r: {"flow": percent(r["G"], r["bgk_published"])}, ONE)
for d in (1, 10):
    def flow(r, d=d):
        sys.path.insert(0, str(HERE / "published"))
        import long_channel
        return {"flow": percent(r["G"], long_channel.boltzmann(d)[0])}
    case("long", f"long channel, delta {d}", "C", .5, "published/long_channel.py", lambda model, m, d=d: [d * (1.37 if model == "EIRENE" else 1), "BGK" if model == "EIRENE" else model, m, 20, 48], (8, 16), flow)
for l, d, who in ((0, 10, ONE + ("EIRENE",)), (1, 10, ("BGK", "ES-BGK", "EIRENE")), (10, 10, THREE)):
    case("vacuum", f"{'slit' if not l else f'channel l/h {l}'} into vacuum, delta {d}", "C", .3, "published/into_vacuum.py", lambda model, m, l=l, d=d: [l, d, "BGK" if model == "EIRENE" else model, m, 30, 48, *(["-", 1.37, "eirene"] if model == "EIRENE" else []), "chain"], (2, 4),
         lambda r: {"flow": percent(r["W"], r["published"])}, who)
for c, kn, sh in (("D5", 10, .01912), ("D4", 1, .009007), ("D3", 1, .057583)):
    case("creep", f"channel between reservoirs, T ratio {dict(D5=1.21, D4=1.96, D3=.16)[c]}, Kn {kn}", "C", dict(D5=.4, D4=.2, D3=1.1)[c], "published/creep_channel.py", old(c, kn), (4, 8), lambda r, sh=sh: {"flow": percent(r["flow"], sh)}, THREE if c == "D5" else ALL)
case("creep", "the same, T ratio 0.16, Shakhov", "B", .3, "published/creep_channel.py", old("D3", 1), (4, 8), lambda r: {"flow": percent(r["flow"], .0611029)}, ("Shakhov",))
case("step", "backward-facing step, Kn 0.01", "C", 1.9, "published/step.py", old(D=24, turned=True), (10, 20), lambda r: {"flow": percent(r["flow"], .1957), "T rms": r["against"]["dsmc"]["T"][0]})
case("boxes", "box-channel-box, 600/300 K, Kn 0.2", "C", 4, "published/box_channel_box.py", old(turned=True), (4, 8), lambda r: {"speed rms": r["rms_max_mean_percent"]["speed Boltzmann"][0], "T rms": r["rms_max_mean_percent"]["T Boltzmann"][0]}, ALL)
for c, d in (("d01", "0.1"), ("d1", 1), ("d10", 10), ("f2", "1, Mach 1.1")):
    case("lid", f"cavity, smooth lid, delta {d}", "C", .1, "published/lid_cavity.py", old(c), (12, 24), lambda r: {"vortex": percent(r["vortex"], r["vortex_reference"]), "T rms": r["rms_and_max_percent"]["blocks"]["T"][0]}, ALL if c == "f2" else THREE)
for c, who, ref in (("u10", "Ghiroldi 2014", .6), ("u50", "Ghiroldi 2014", .7)):
    case("lid", f"cavity, uniform lid, delta {c[1:]}", "C", ref, "published2/uniform_lid.py", new(c), (16, 32), lambda r, who=who: {"vortex": r["G_percent"][who]})
for Re, U in ((100, .05), (400, .05)):
    case("continuum", f"cavity, Navier-Stokes, Re {Re}, Kn {np.sqrt(np.pi) * U / Re:.4f}", "NS", .001, "published2/continuum_cavity.py", lambda model, m, Re=Re, U=U: [Re, U, model, m, 24], (24, 48), lambda r: {"u, v rms": r["percent_of_lid"]["rms"]}, THREE[:3])
for c, kn in (("su1", 1), ("su05", .5), ("su01", .1)):
    case("warm", f"cavity, walls 263-283 K, Kn {kn}", "C", .5, "published2/thermal_cavity.py", new(c), (20, 40), lambda r: {"T rms": r["rms_and_max_percent"]["fdm"]["T"][0], "q rms": r["rms_and_max_percent"]["fdm"]["qy"][0], "u rms": r["rms_and_max_percent"]["fdm"]["ux"][0]})
for c, kn in (("030", .3), ("013", .13), ("005", .05)):
    case("hot", f"cavity, bottom 600 K, rest 300 K, Kn {kn}", "C", .2, lambda model: f"published2/{'hot_walls_groups' if model in GROUPS else 'heated_cavity'}.py", lambda model, m, c=c: ["cavity", c, model, m, 48] if model in GROUPS else new(c)(model, m), (20, 40),
         lambda r: {"heat": r["gates"]["percent"]["heat"] if "gates" in r else r["percent"]["bottom"]["mean"], "q rms": r["percent"]["centre"]["rms"]}, ALL)
for c in ("4_25", "4_05", "4_01", "10_25", "10_05"):
    ratio, kn = c.split("_")
    case("plates", f"plates, T ratio {ratio}, Kn {float(kn) / 10:g}", "C", .6, lambda model: f"published2/plates{'_groups' * (model in GROUPS)}.py", lambda model, m, c=c: [c, model, m, 48] if model in GROUPS else new(c, extra=(32,))(model, m), (16, 32),
         lambda r: {"heat": r["rms_and_max_percent"]["dsmc"]["heat_percent"], "T rms": r["rms_and_max_percent"]["dsmc"]["T"][0]}, ALL)
for kn in ("0.2", "1", "5"):
    case("bar", f"solid hot bar in a cold box, Kn {kn}", "C", 1, lambda model: f"published2/{'hot_walls_groups' if model in GROUPS else 'beam'}.py", lambda model, m, kn=kn: ["bar", f"{kn}_0.81", model, m, 48] if model in GROUPS else new(f"{kn}_0.81")(model, m), (4, 8),
         lambda r: (lambda p: {"heat": p["heat"], "force": p["force_x"]})(r["gates"]["percent"] if "gates" in r else r["percent"]), ALL)
for beam, kn in (("8", "10.0"), ("8", "1.0"), ("8", "0.3"), ("8", "0.1"), ("3", "1.0"), ("3", "0.3")):
    case("gas", f"hot gas beam ({beam} x 300 K) into cold gas, Kn {kn}", "C", .1, "gas_beam_box.py", lambda model, m, a=(beam, kn): [*a, model, m], (20, 40), lambda r: {f"{q} rms": r["rms_max_mean_percent"][q][0] for q in ("n", "T")}, tuple(m for m in ALL if m != "EIRENE"))
for c, mach in (("su205", 2.05), ("hu65", 6.5), ("hu90", 9)):
    case("shock", f"shock wave, Mach {mach}", "C", .5, "published2/shock.py", lambda model, m, c=c: [c, "BGK" if model == "EIRENE" else model, m, 60, 48, "-", *(["eirene"] if model == "EIRENE" else [])], (40, 60),
         lambda r: {"T rms": r["rms_and_max_percent"]["Boltzmann"]["T"][0], "n rms": r["rms_and_max_percent"]["Boltzmann"]["rho"][0]}, ALL if c == "su205" else THREE)          # groups find no solution in any of the three (100 s each): one is enough to see when that changes
case("cylinder", "square cylinder at Mach 5, Kn 0.13", "C", 1.7, "published2/cylinder.py", lambda model, m: [model, m, 48], (6, 10),
     lambda r: {"T rms": r["rms_and_max_percent"]["boltzmann"]["T"][0], "shear side": r["rms_and_max_percent"]["boltzmann"]["Pt_side"][0]}, ("ES-BGK",), timeout=3600)            # the solver finds no solution with the others


def run(c, model, m):
    """One case on one mesh: {"values": ...} or {"failed": reason}."""
    t = time.time()
    try:
        p = subprocess.run([sys.executable, str(HERE / (c["script"](model) if callable(c["script"]) else c["script"])), *map(str, c["args"](model, m))], capture_output=True, text=True, timeout=c["timeout"], env=dict(os.environ, OMP_NUM_THREADS="1"))
        r = json.loads(p.stdout.strip().splitlines()[-1]) if p.stdout.strip() else {"failed": p.stderr.strip().splitlines()[-1][:160]}
        out = {"failed": r["failed"]} if "failed" in r else {"values": {k: round(float(v), 4) for k, v in c["values"](r).items()}}
    except subprocess.TimeoutExpired:
        out = {"failed": "too slow"}
    except Exception as e:                                          # a broken case must not hide the others
        out = {"failed": f"{type(e).__name__}: {e}"[:160]}
    return dict(case=c["label"], cls=c["cls"], model=model, mesh=m, level=c["meshes"].index(m), seconds=round(time.time() - t, 1), **out)


def table(results, before=None, models=MODELS, asked=None):
    """asked: (case, model, level) of the runs that were wanted; then old runs that are not there count as failed. Returns the number of new failures."""
    key = lambda rs: {(r["case"], r["model"], r["level"]): r for r in rs or ()}
    now, was = key(results), key(before)

    def cell(data, label, model, q):
        a, b = (data.get((label, model, i), {}).get("values", {}).get(q) for i in (0, 1))
        return (b, None if a is None else abs(b - a)) if b is not None else (None, None)
    print(f"{'':46s} {'':10s} {'ref':>4s} " + "".join(f"{m:>17s}" for m in models))
    changed = 0
    for cls, title in (("NS", "NS Navier-Stokes: the limit for a dense gas"), ("A", "A  exact"), ("B", "B  same model equation: tests the solver"), ("C", "C  Boltzmann equation, DSMC, measurement: tests the physics")):
        print(title)
        for c in CASES:
            rows = [r for (label, _, _), r in now.items() if label == c["label"]]
            if c["cls"] != cls or not rows:
                continue
            quantities = list(dict.fromkeys(q for r in rows for q in r.get("values", {}))) or ["-"]
            for i, q in enumerate(quantities):
                text = ""
                for model in models:
                    v, e = cell(now, c["label"], model, q)
                    if v is None:
                        text += f"{'failed' if any(r['model'] == model and 'failed' in r for r in rows) else '.':>17s}"
                        continue
                    s = f"{v:+.1f}" if "rms" not in q else f"{v:.1f}"
                    s += f" ({e:.1f})" if e is not None else " (?)"
                    v0, e0 = cell(was, c["label"], model, q)
                    if v0 is not None and abs(v - v0) > .1:
                        s = f"was {v0:.1f}: " + s
                        changed += 1
                    text += f"{s:>17s}"
                print(f"{c['label'] if not i else '':46s} {q:10s} {c['ref'] if not i else '':>4} " + text)
    for r in now.values():
        if "failed" in r:
            print(f"failed: {r['case']}, {r['model']}, mesh {r['mesh']}: {r['failed']}")
    if before:
        lost = [k for k, r in was.items() if "values" in r and "values" not in now.get(k, {}) and (k in now or asked is None or k in asked)]
        for label, model, level in lost:
            print(f"WORKED BEFORE, NOW {'FAILS' if (label, model, level) in now else 'MISSING'}: {label}, {model}, {('coarse', 'fine')[level]} mesh")
        print(f"{changed} cells differ from the earlier run by more than 0.1; {len(lost)} runs worked before and now fail or are missing")
        return len(lost)
    return 0


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--only", nargs="*", help=f"of {sorted({c['name'] for c in CASES})}", choices=sorted({c["name"] for c in CASES}))
    p.add_argument("--models", nargs="*", default=list(MODELS), choices=ALL)
    p.add_argument("--save")
    p.add_argument("--read")
    p.add_argument("--against", default=str(HERE / "published2/results/overview.jsonl"))
    a = p.parse_args()
    load = lambda f: [json.loads(x) for x in Path(f).read_text().splitlines()] if f and Path(f).exists() else None
    if a.read:
        results, asked = load(a.read), None
    else:
        todo = [(c, model, m) for c in CASES if not a.only or c["name"] in a.only for model in c["models"] if model in a.models for m in c["meshes"]]
        results, asked = [], {(c["label"], model, c["meshes"].index(m)) for c, model, m in todo}
        with ThreadPoolExecutor(a.jobs) as pool:
            for r in pool.map(lambda x: run(*x), todo):
                results.append(r)
                print(f"{len(results)}/{len(todo)} {r['case']}, {r['model']}, mesh {r['mesh']}: {r['seconds']} s", file=sys.stderr, flush=True)
                if a.save:
                    with open(a.save, "a" if len(results) > 1 else "w") as f:
                        f.write(json.dumps(r) + "\n")
    lost = table(results, load(a.against) if not (a.read and Path(a.read).resolve() == Path(a.against).resolve()) else None, [m for m in ALL if m in a.models], asked)
    sys.exit(1 if lost else 0)
