"""Mean energy of the D2 that comes down through the gates, from case "gate" (gates take out D2 from both sides).
What flies straight up from the walls below left at 300 K (mean energy 2 kT); it is counted separately in case "loop" and taken off here.
Usage: coupling_down_temperature.py <folder with gate/> <folders with loop/> ...   (EIRENE reader modules)"""
import os, sys
import numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__))); F = sys.argv[1:]; sys.argv = sys.argv[:1]
exec(open("noise.py").read().split('K=["30"')[0])
def load44(p):
    e = read_eirene_data_fields(p + "/b2mn.exe.dir/fort.44"); return {k.replace(" ", ""): np.asarray(v) for k, v in (e if isinstance(e, dict) else vars(e)).items()}
g = load44(F[0] + "/gate"); L = [load44(f + "/loop") for f in F[1:]]; kT2 = 2 * 300 / 11604.518
for name, ss in (("plasma", range(1, 8)), ("returned through gate 1", [8]), ("returned through gate 2", [9])):
    n = sum(g[f"wldnm({s})"][:105].astype(float) for s in ss)[[103, 104]]; E = sum((g[f"wldnm({s})"] * g[f"ewldm({s})"])[:105].astype(float) for s in ss)[[103, 104]]
    up = np.mean([sum(l[f"wldnm({s})"][:105].astype(float) for s in ss)[[103, 104]] for l in L], 0); down = np.mean([-sum(l[f"wldrm({s})"][:105].astype(float) for s in ss)[[103, 104]] for l in L], 0)
    print("%-24s both ways %s (loop: up %s + down %s), T of what comes down %s K" % (name, n.round(-17), up.round(-17), down.round(-17), ((E - up * kT2) / np.maximum(n - up, 1) / 2 * 11604.518).round()))
