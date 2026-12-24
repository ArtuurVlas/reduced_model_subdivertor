"""Free-molecular fields (EIRENE without collisions) against EIRENE with collisions, cells fully inside the walls.
Argument: npz with the EIRENE fields per triangle (tri, share, n_/T_/ur_/uz_<Kn>_<coll|nocoll>)."""
import sys, numpy as np
E = np.load(sys.argv[1]); t = E["tri"]
a = .5 * abs((t[:, 1, 0] - t[:, 0, 0]) * (t[:, 2, 1] - t[:, 0, 1]) - (t[:, 1, 1] - t[:, 0, 1]) * (t[:, 2, 0] - t[:, 0, 0]))
ok = E["share"] > .998; w = a[ok]
print("cells used %d of %d, area %.4f of %.4f m2" % (ok.sum(), len(ok), w.sum(), a.sum()))
for k in ("30", "10", "5", "2p5"):
    f, c = ({q: E[f"{q}_{k}_{s}"][ok] for q in ("n", "ur", "uz", "T")} for s in ("nocoll", "coll"))
    d = f["n"] / c["n"] - 1; du = np.hypot(f["ur"] - c["ur"], f["uz"] - c["uz"]); u = np.hypot(c["ur"], c["uz"])
    rms = lambda x: np.average(x**2, weights=w)**.5
    print("Kn %-4s density mean %+.2f %%, rms %.2f %%, worst %.1f %% | velocity rms %.1f of %.0f m/s | T rms %.2f K"
          % (k, 100 * np.average(d, weights=w), 100 * rms(d), 100 * abs(d).max(), rms(du), rms(u), rms(f["T"] - c["T"])))
