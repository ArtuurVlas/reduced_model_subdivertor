"""The gas that comes down through the gates, from EIRENE's trajectories (gate_trace.sh): every crossing with place, direction and energy, as collisions/dvm.py wants it (argument arriving).
EIRENE's weights become 1/s through its own count of the same crossings (fort.44, wldnm per source and gate; the gates are turned round in these runs, so wldnm = down), one factor per source.
Usage: gate_flow.py <traced case> <passes to leave out>     prints how the gas comes in, and checks the count, the split over the gates and the energy against fort.44"""
import glob, json, re, sys
import numpy as np
GATES = {104: "gate1", 105: "gate2"}; EV, M_D2 = 1.602176634e-19, 4.0282035 * 1.66053907e-27


def tallies(path):
    """{name as in fort.44, without spaces: values}"""
    out, name = {}, None
    for l in open(path):
        if l.startswith("*eirene data field"):
            name = re.sub(r"\s", "", l[18:l.index("with size")]); out[name] = []
        elif name:
            try: out[name] += [float(x) for x in l.split()]
            except ValueError: name = None
    return {k: np.array(v) for k, v in out.items()}


def crossings(case, skip, species=2):
    """(table with columns gate, x, y [m], velocity x, y, z [m/s], strength [1/s], energy [eV]) of what comes down, mean over the passes from skip on; (factor per pass, source and gate); the tallies of those passes."""
    a = np.fromfile(case + "/gate.bin").reshape(-1, 12); a = a[a[:, 3] == species]; files = sorted(glob.glob(case + "/snap/fort.44.*")); assert len(files) == a[:, 0].max(), (len(files), a[:, 0].max())
    S = {}
    surfaces = json.load(open(case + "/eirene_add_surfaces.input.json"))["ADDITIONAL_SURFACES"]["SURFACES"]
    for s in surfaces:
        if s["ILIM"] in GATES:
            e = np.subtract(s["P2"][:2], s["P1"][:2]); n = np.array([e[1], -e[0]]) / np.hypot(*e); S[s["ILIM"]] = n if n[1] < 0 else -n        # towards the sub-divertor
    out, factor, tal = [], [], []
    for i in range(skip, len(files)):
        t = tallies(files[i]); tal.append(t); p = a[a[:, 0] == i + 1]; down = sum((p[:, 4] == g) * (p[:, 7:9] @ n) for g, n in S.items()) > 0; p = p[down]
        for s in np.unique(p[:, 1]):
            q = p[p[:, 1] == s]; name = ("wldnm" if species == 2 else "wldna") + "(%d)" % s; c = [t[name][g - 1] for g in GATES]; w = [q[q[:, 4] == g, 11].sum() for g in GATES]
            f = sum(c) / sum(w); factor.append((i, s, *(x / max(y, 1e-300) / f for x, y in zip(c, w)), len(q), sum(c)))
            speed = np.sqrt(2 * q[:, 10] * EV / M_D2); d = q[:, 7:10] / np.linalg.norm(q[:, 7:10], axis=1)[:, None]
            out.append(np.column_stack([q[:, 4], q[:, 5:7] / 100, d * speed[:, None], q[:, 11] * f / (len(files) - skip), q[:, 10]]))
    return np.concatenate(out), np.array(factor), tal


def arriving(case, skip, x=1.):
    """gate -> {"place" (N, 2) [m], "velocity" (N, 3) [m/s], "strength" (N) [1/(m s)]}: the argument arriving of collisions/dvm.py. x: all flows times x (RATE of the run)."""
    a = crossings(case, skip)[0]
    return {name: {"place": a[k, 1:3], "velocity": a[k, 3:6], "strength": x * a[k, 6]} for g, name in GATES.items() for k in [a[:, 0] == g]}


if __name__ == "__main__":
    a, f, tal = crossings(sys.argv[1], int(sys.argv[2])); np.set_printoptions(linewidth=180, suppress=True, precision=4)
    print("pass, source, EIRENE's count / trace per gate (over the mean of the two), crossings, D2 down [1/s]:")
    for r in f: print("  %d %d  %.5f %.5f  %7d  %.3e" % tuple(r))
    for g, name in GATES.items():
        c = np.mean([t["wldnm(0)"][g - 1] for t in tal]); E = np.mean([t["wldnm(0)"][g - 1] * t["ewldm(0)"][g - 1] for t in tal]) / c; q = a[a[:, 0] == g]; w = q[:, 6]
        print("%s: %d crossings; flux trace / fort.44 %.5f; mean energy %.4f against %.4f eV" % (name, len(q), w.sum() / c, w @ q[:, 7] / w.sum(), E))
        phi = np.degrees(np.arctan2(q[:, 4], q[:, 3])); print("   direction in the plane, 15 degrees each from -180; share of the flux in percent, below and above 0.3 eV")
        for k in (q[:, 7] < .3, q[:, 7] >= .3): print("   %5.1f %% of the flux:" % (100 * w[k].sum() / w.sum()), (100 * np.histogram(phi[k], np.arange(-180, 181, 15), weights=w[k])[0] / w[k].sum()).round(1)[:24])
        s = (q[:, 1] - q[:, 1].min()) / np.ptp(q[:, 1]); print("   along the gate, tenths from its left end [%]:", (100 * np.histogram(s, 10, (0, 1), weights=w)[0] / w.sum()).round(1))
