"""Temperature groups with Shakhov instead of ES-BGK in the cold group (group 0), side by side: the table of docs/research/2026-12-27-groups-with-shakhov.md.
Published benchmarks and gas beam box from published2/results/overview.jsonl (benchmarks.py with "groups" and "groups Shakhov"), real D2 from groups_shakhov.jsonl.
Where there is no hot gas groups.solve IS dvm.solve with the model of the cold group (groups.py, N == 1), so there the columns ES-BGK and Shakhov of the overview are used.
Usage: python3 docs/research/reference_checks/groups_shakhov.py | ... sturdy (dense gas and strong pumping, no reference) | ... collect <run folder>: makes groups_shakhov.jsonl from the output of hot_molecules/{all_models_dsmc,hot_fields,thin_limit}.py"""
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILE = HERE / "groups_shakhov.jsonl"


def collect(folder):
    folder, out = Path(folder), []
    for name, short in (("es", "groups"), ("shakhov", "groups Shakhov")):
        for f in sorted(folder.glob(f"m_{name}_*.txt")):
            lines = f.read_text().splitlines()
            case = lines[0].split("|")[0].strip()
            v = re.search(r"pumped ([\d.]+) \( *([-+][\d.]+) %\), gates +([-+][\d.]+) +([-+][\d.]+) %, mean density +([-+][\d.]+) %, ([\d.]+) s", lines[-1])
            out.append(dict(set="hot gas through the gates", case=case, model=short, pumped=float(v[2]), gate1=float(v[3]), gate2=float(v[4]), density=float(v[5]), seconds=float(v[6])))
        for f in sorted(folder.glob(f"b_{name}_*.txt")):
            v = re.search(r"pumped ([\d.]+) .* ([\d.]+) s, DSMC ([\d.]+)", f.read_text().splitlines()[-1])
            out.append(dict(set="gas set free below the gates", case=f.stem.split("_")[-1], model=short, pumped=round(100 * (float(v[1]) / float(v[3]) - 1), 2), seconds=float(v[2])))
    case = None
    for l in (folder / "m_cold.txt").read_text().splitlines():
        if "|" in l:
            case = l.split("|")[0].strip()
        elif v := re.search(r"^ *\d (Shakhov|ES-BGK), real D2 +pumped [\d.]+ \( *([-+][\d.]+) %\), gates +([-+][\d.]+) +([-+][\d.]+) %, mean density +([-+][\d.]+) %, ([\d.]+) s", l):
            out.append(dict(set="cold gas through the gates (one gas)", case=case, model="groups Shakhov" if v[1] == "Shakhov" else "groups", pumped=float(v[2]), gate1=float(v[3]), gate2=float(v[4]), density=float(v[5]), seconds=float(v[6])))
    for f in sorted(folder.glob("f_*.txt")):
        for l in f.read_text().splitlines():
            if v := re.search(r"^ *groups_(es|shakhov) +pumped +([-+][\d.]+) % +gates +([-+][\d.]+) +([-+][\d.]+) % +density mean +([-+][\d.]+) rms +([\d.]+) % +T rms +([\d.]+) % +([\d.]+) s", l):
                out.append(dict(set="whole fields", case=f.stem[2:], model="groups" if v[1] == "es" else "groups Shakhov", pumped=float(v[2]), gate1=float(v[3]), gate2=float(v[4]), density=float(v[5]), density_rms=float(v[6]), T_rms=float(v[7]), seconds=float(v[8])))
    FILE.write_text("".join(json.dumps(r) + "\n" for r in out))
    print(len(out), "runs")


def sturdy(only=None):
    """No reference: do both variants find a solution in the sub-divertor (30 mm mesh) where it gets hard: dense gas, a pump that takes 30 % or everything, only cold gas, 12 % at 20000 K, or everything hot and drifting?"""
    sys.path.insert(0, str(HERE / "published"))
    import time
    from common import groups, negative, steady
    from radiosity.geometry import load_geometry
    geo = load_geometry(str(HERE.parents[2] / "geometries/jt60sa_subdivertor.toml"))
    inflow = {"cold": lambda n: {"gate1": [{"n": n, "T": 300.0}], "gate2": [{"n": n, "T": 300.0}]},
              "12 % of the flux at 20000 K": lambda n: {g: [{"n": .88 * n, "T": 300.0}, {"n": .12 * n * (300 / 20000)**.5, "T": 20000.0}] for g in ("gate1", "gate2")},
              "all hot, drifting": lambda n: {"gate1": [{"n": n, "T": 1500.0, "V": [-500, -500, 0]}], "gate2": [{"n": n, "T": 1000.0, "V": [300, -500, 0]}]}}
    for name, gas in inflow.items():
        if only and not name.startswith(only):
            continue
        for n in (3.6e19, 3.6e20, 1.8e21):
            for pump in (.3, 1.0):
                for model, es in (("groups", True), ("groups Shakhov", False)):
                    t = time.time()
                    solve = lambda part, start: groups.solve(geo, .03, gas(n * part), es=es, zeta_pump=pump, start=start)
                    try:
                        try:
                            s, how = solve(1, None), "at once"
                        except RuntimeError:
                            s, how = steady(solve), "from thinner gas in steps"
                        out = dict(how=how, pumped=round(float(s["fractions"]["pumped"]), 5), balance=round(float(s["balance"]), 5), negative=None if es else negative(s))
                    except RuntimeError as e:
                        out = dict(failed=str(e)[:120])
                    print(json.dumps(dict(inflow=name, n=n, pump=pump, model=model, seconds=round(time.time() - t, 1), **out)), flush=True)


NAMES = {"allcold_10": "all cold, Kn 2.5, 10 mm", "allhot0_10": "all inflow hot, no drift, Kn 2.5, 10 mm", "allhot_10": "all inflow hot and drifting, Kn 2.5, 10 mm", "allhot_15": "the same, 15 mm", "k03_h12": "Kn 0.3, 12 % hot",
         "k1_3000": "Kn 1, 30 % at 3000 K", "k1_cold": "Kn 1, cold", "k1_h12": "Kn 1, 12 % hot", "20000": "20000 K", "2900": "2900 K", "measured": "measured JT-60SA inflow"}
NOT_RUN = ("shock wave, Mach 6.5", "shock wave, Mach 9", "square cylinder at Mach 5, Kn 0.13")          # hot gas, but not in the overview for the groups: neither variant finds a solution (groups_shakhov_runs.jsonl)


def nearer(a, b, change=0, small=.1):
    """Which of two differences is nearer to zero. change: of the last mesh step."""
    if a is None or b is None:
        return "-"
    d = round(abs(a) - abs(b), 6)
    return "same" if abs(d) <= small else "not settled" if change > max(abs(a), abs(b)) else "Shakhov" if d > 0 else "ES-BGK"


def main():
    rows = [json.loads(l) for l in (HERE / "published2/results/overview.jsonl").read_text().splitlines()]
    run = {(r["case"], r["model"], r["level"]): r for r in rows}
    count = {}
    print("| Case | quantity | groups, ES-BGK | groups, Shakhov | nearer |\n|---|---|---|---|---|")
    for case in dict.fromkeys(r["case"] for r in rows if r["cls"] == "C"):
        hot = case in NOT_RUN or any(k[0] == case and k[1] in ("groups", "groups Shakhov") for k in run)
        pair = ("groups", "groups Shakhov") if hot else ("ES-BGK", "Shakhov")
        q = dict.fromkeys(q for m in pair for i in (0, 1) for q in run.get((case, m, i), {}).get("values", {})) or {"-": None}
        for i, name in enumerate(q):
            v = [[run.get((case, m, l), {}).get("values", {}).get(name) for l in (0, 1)] for m in pair]
            text = lambda x: "no solution" if x[1] is None else (f"{x[1]:.2f}" if "rms" in name else f"{x[1]:+.2f}") + (f" ({abs(x[1] - x[0]):.2f})" if x[0] is not None else "")
            w = nearer(v[0][1], v[1][1], max((abs(x[1] - x[0]) for x in v if None not in x), default=0))
            count.setdefault(("hot gas" if hot else "one gas"), {}).setdefault(w, []).append(case)
            print(f"| {(case + ('' if hot else ' *')) if not i else ''} | {name} | {text(v[0])} | {text(v[1])} | {w} |")
    real = [json.loads(l) for l in FILE.read_text().splitlines()]
    for what in dict.fromkeys(r["set"] for r in real):
        for case in dict.fromkeys(r["case"] for r in real if r["set"] == what):
            a, b = (next((r for r in real if (r["set"], r["case"], r["model"]) == (what, case, m)), {}) for m in ("groups", "groups Shakhov"))
            for i, (k, name) in enumerate((("pumped", "pumped"), ("density", "mean density"), ("density_rms", "density rms"), ("T_rms", "T rms"))):
                if k in a or k in b:
                    w = nearer(a.get(k), b.get(k))
                    count.setdefault("real D2, " + what, {}).setdefault(w, []).append(case)
                    print(f"| {f'D2, {what}: ' + NAMES.get(case, case.replace('jt60sa_subdivertor ', '').replace(', 0 of the flux at 300 K', '')) if not i else ''} | {name} | {a.get(k, 'no solution')} | {b.get(k, 'no solution')} | {w} |")
    print()
    for k, v in count.items():
        print(k + ":", ", ".join(f"{w} {len(c)}" for w, c in sorted(v.items())))


if __name__ == "__main__":
    collect(sys.argv[2]) if sys.argv[1:2] == ["collect"] else sturdy(*sys.argv[2:]) if sys.argv[1:2] == ["sturdy"] else main()
