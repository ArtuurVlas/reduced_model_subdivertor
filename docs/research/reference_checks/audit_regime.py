"""DG solver over the whole range of Kn: convergence, time, resolution. Arguments: case (cold, hotwall, hotgas), mesh size [m], D, S, prandtl, "scan" (each Kn starts from the one before)
or "cold" (each from scratch), Kn values from high to low. Results are kept in /tmp/claude-2538070/audit/ for audit_fluid.py."""
import sys, time, warnings
from pathlib import Path
import numpy as np
W = str(Path(__file__).resolve().parents[3]); sys.path.insert(0, W)
from radiosity.geometry import load_geometry
from collisions import dvm
warnings.simplefilter("always"); geo = load_geometry(W + "/geometries/jt60sa_subdivertor.toml"); A = {"gate1": .5, "gate2": .5}
case, h, D, S, pr, mode = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), sys.argv[6]; Tw = 812. if case == "hotwall" else 300.; s = mesh = None
for Kn in map(float, sys.argv[7:]):
    n = 9e19 / Kn; g = {k: {"n": n, "T": 300.} for k in A}
    if case == "hotgas": g = {"gate1": {"n": n, "T": 1500., "V": (-500., -500., 0.)}, "gate2": {"n": n, "T": 1000., "V": (300., -500., 0.)}}
    if s is not None and mode == "scan":     # the scaled unknowns: density in units of the inflow, so the last solution fits as it is
        start = s
    else: start = None
    t = time.time()
    try: s = dvm.solve(geo, h, g, absorbance=A, D=D, S=S, mesh=mesh, accelerate=True, T_wall=Tw, T_reflect={k: Tw for k in A}, tol=1e-5, prandtl=pr, start=start)
    except Exception as e: print("%s Kn %g FAILS after %.0f s: %s: %s" % (case, Kn, time.time() - t, type(e).__name__, str(e)[:120]), flush=True); break
    mesh = s["mesh"]; w = mesh.area; nm = np.average(s["n"], weights=w); T = np.average(s["T"], weights=w * s["n"]); lam = dvm.RATE_EIRENE * nm      # collision rate at the mean density
    mu = dvm.K_B * T / dvm.RATE_EIRENE; vb = np.sqrt(2 * dvm.K_B * T / dvm.M_D2); mfp = np.sqrt(np.pi) / 2 * vb / lam; mach = np.hypot(*s["u"].T) / np.sqrt(5 / 3 * dvm.K_B * s["T"] / dvm.M_D2)
    print("%-7s Kn %-6g h %g D %d S %d Pr %.2f | %s | mean n/n_in %.3f T %.1f K p %.3g Pa, mfp %.2g mm, mfp/45 mm %.3g, cell/mfp %.1f, Mach max %.2f | sweeps %d gmres %s err %.0e bal %.0e %.1f s"
          % (case, Kn, h, D, S, pr, " ".join("%.5f" % float(x) for x in s["fractions"].values()), nm / n, T, nm * dvm.K_B * T, mfp * 1e3, mfp / .045, h / mfp, mach.max(), s["sweeps"], s["gmres"], s["history"][-1], s["balance"] - 1, time.time() - t), flush=True)
    np.savez("/tmp/claude-2538070/audit/%s_Kn%g_h%g_D%d_S%d_Pr%.2f.npz" % (case, Kn, h, D, S, pr), xy=mesh.xy, tri=mesh.tri, n=s["n"], u=s["u"], T=s["T"], q=s["q"], f=[float(x) for x in s["fractions"].values()])
