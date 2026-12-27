"""Tables of the runs of the second round from results/*.jsonl: every quantity on every mesh, then what more directions (D), speeds (S) or a larger strip change. Run from the root: python3 docs/research/reference_checks/published2/summary2.py [thermal lid plates plates_groups beam heated shock cylinder]"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
F = lambda r, who, q, i=0: r["rms_and_max_percent"].get(who, {}).get(q, [None, None])[i]
VALUES = {
    "thermal": {"rms T": lambda r: F(r, "fdm", "T"), "qx": lambda r: F(r, "fdm", "qx"), "qy": lambda r: F(r, "fdm", "qy"), "Pxy": lambda r: F(r, "fdm", "Pxy"), "ux": lambda r: F(r, "fdm", "ux"), "uy": lambda r: F(r, "fdm", "uy"),
                "T | Jaiswal": lambda r: F(r, "fine", "T"), "qy | Jaiswal": lambda r: F(r, "fine", "qy"), "ux | Jaiswal": lambda r: F(r, "fine", "ux"), "T | DSMC": lambda r: F(r, "dsmc", "T")},
    "lid": {"G": lambda r: r["G"], **{f"% {k}": (lambda r, k=k: r["G_percent"].get(k)) for k in ("Ghiroldi 2014", "Frezzotti 2011", "BGK, Frezzotti 2009", "BGK and S, Varoutis")},
            **{f"rms {k}": (lambda r, k=k: r.get("rms_and_max_percent", {}).get(k, [None])[0]) for k in ("Su ux", "Su uy", "Jaiswal fine Ux", "Jaiswal fine Uy", "Jaiswal fine T", "Jaiswal dsmc Ux", "Jaiswal dsmc Uy")}},
    "plates": {"heat % DSMC": lambda r: r["rms_and_max_percent"]["dsmc"]["heat_percent"], "heat % Boltzmann": lambda r: r["rms_and_max_percent"]["M15"]["heat_percent"], "rms T": lambda r: F(r, "dsmc", "T"), "n": lambda r: F(r, "dsmc", "rho"), "P": lambda r: F(r, "dsmc", "P"), "T | Boltzmann": lambda r: F(r, "M15", "T")},
    "beam": {"heat %": lambda r: r.get("percent", {}).get("heat"), "force x %": lambda r: r.get("percent", {}).get("force_x"), "force y %": lambda r: r.get("percent", {}).get("force_y"), "heat": lambda r: r["totals"]["heat"],
             "surface: q rms": lambda r: r.get("surface boltzmann", {}).get("Q", [None])[0], "q rms, > 0.2 from corners": lambda r: r.get("surface boltzmann", {}).get("Q", [None] * 3)[2], "P rms, > 0.2 from corners": lambda r: r.get("surface boltzmann", {}).get("P", [None] * 3)[2],
             "q | DSMC": lambda r: r.get("surface dsmc", {}).get("Q", [None] * 3)[2]},
    "heated": {"heat bottom %": lambda r: r["percent"]["bottom"]["mean"], "rms bottom": lambda r: r["percent"]["bottom"]["rms"], "mean centre %": lambda r: r["percent"]["centre"]["mean"], "rms centre": lambda r: r["percent"]["centre"]["rms"], "heat": lambda r: r["heat"]},
    "shock": {f"{q} {w}": (lambda r, q=q, w=w: F(r, w, q)) for w in ("Boltzmann", "DSMC", "experiment") for q in ("rho", "T", "u", "q", "P")},
    "cylinder": {**{f"rms {q}": (lambda r, q=q: F(r, "boltzmann", q)) for q in ("T", "u", "rho")}, "T peak": lambda r: r["T_peak"], "x at T = 3": lambda r: r["x_at_T3"], **{f"{q} %": (lambda r, q=q: F(r, "boltzmann", q)) for q in ("Pn_front", "Pn_side", "Pt_front", "Pt_side")},
                 **{f"{q} DSMC": (lambda r, q=q: F(r, "dsmc", q)) for q in ("T", "u", "rho", "Pt_side")}},
}


VALUES["plates_groups"] = VALUES["plates"]


def main(which):
    for name in which:
        f = HERE / "results" / f"{name}.jsonl"
        if not f.exists():
            continue
        runs = {}
        for l in f.read_text().splitlines():
            r = json.loads(l)
            runs[r["case"], r["model"], r["m"], r["D"], r.get("S"), r.get("H", r.get("L"))] = r                  # the last of equal runs counts
        base = {}
        for (c, a, m, D, S, H), r in runs.items():
            base.setdefault((c, a), {}).setdefault(m, []).append(((D, S or 0, H or 0), r))
        std = {}
        print(f"\n== {name}")
        for q, value in VALUES[name].items():
            for (c, a), by_m in base.items():
                usual = min(x[0][0] for v in by_m.values() for x in v)
                row = []
                for m in sorted(by_m):
                    v = [(k, r) for k, r in by_m[m] if k[0] == usual]
                    if v:
                        k, r = next(((k, r) for k, r in v if (k[2] in (0, 32, 60))), v[0])
                        std[c, a, m] = k
                        row.append((m, value(r)))
                if any(v is not None for _, v in row):
                    print(f"  {q:28s} {c:12s} {a:12s}", "  ".join(f"{m}: {v:.5g}" for m, v in row if v is not None))
        print("  -- directions, speeds, size")
        for (c, a, m), k0 in std.items():
            others = [(k, r) for k, r in base[c, a][m] if k != k0]
            r0 = next(r for k, r in base[c, a][m] if k == k0)
            for k, r in others:
                d = {q: (round(value(r0), 4), round(value(r), 4)) for q, value in VALUES[name].items() if value(r) is not None and value(r0) is not None}
                print(f"  {c} {a} {m}: D, S, H {k0} -> {k}:", d)


if __name__ == "__main__":
    main(sys.argv[1:] or list(VALUES))
