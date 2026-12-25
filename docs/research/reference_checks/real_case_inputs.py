"""How much do neutral collisions change the pumping in a real case? EIRENE alone, plasma frozen (time step 1e-12 s): a copy of a production run in scratch, with
counting gates (open, turned round: wldnm = D2 coming down, with its energy spectrum in run.log; -wldrm = going up). Nothing in solps-iter is changed.
Usage: real_case_inputs.py <run> <new folder> <all|no_d2d2|only_d2d2|none> <factor on the particles> <iterations>; run it with coupling_test_run.csh, read it with real_case_compare.py
  all: as in the run (BGK for D-D, D-D2, D2-D2); no_d2d2: D2-D2 off; only_d2d2: the other three off (then the D2 below the gates is a closed problem for a D2 model); none: all four off (rate x 1e-12, not removed: see coupling_test_inputs.py)"""
import json, os, shutil, sys
from pathlib import Path
R = Path("/data/leuven/380/vsc38070/solps-iter/runs/JT60SA_narrow_Donly"); src, new, mode, factor, its = R / sys.argv[1], Path(sys.argv[2]), sys.argv[3], float(sys.argv[4]), sys.argv[5]
if "/solps-iter/" in str(new.resolve()): sys.exit("not inside solps-iter")
new.mkdir(parents=True); work = new / "b2mn.exe.dir"
for d in ("", "tracing", "output", "batch_av", "run_av"): (work / d).mkdir()
for f in (*src.glob("b2.*.parameters"), *(src / x for x in ("b2mn.dat", "b2fstati", "b2faveri", "mesh.extra", "input.dat", "user_data.input", "fort.13", "fort.33", "fort.34", "fort.35")), *src.glob("eirene_AMData.json")):
    shutil.copy(f, new)
for f in ("b2fgmtry", "b2fpardf", "b2frates"): shutil.copy((src if (src / f).exists() else R / "baserun") / f, work)
for f in ("AMJUEL", "AMMONX", "HYDHEL", "METHANE", "H2VIBR", "SPUTER", "PHOTON", "fort.21", "fort.22"):
    if (src / f).exists(): (new / f).symlink_to((src / f).resolve())
def find(o, key):
    if isinstance(o, dict):
        if key in o: yield o
        for v in o.values(): yield from find(v, key)
    elif isinstance(o, list):
        for v in o: yield from find(v, key)
e = json.loads((src / "eirene.input.json").read_text())
for s in next(find(e, "STRATA"))["STRATA"]: s["NPTS"] = int(s["NPTS"] * factor)
for t in find(e, "NPTC"): t["NPTC"] = int(t["NPTC"] * factor)
zero = {"IDIREC": 0, "ISRFCLL": 0, "ISPCOPT": 0, **{k: 0.0 for k in ("SPC_SHIFT", "SPCPLT_X", "SPCPLT_Y", "SPCPLT_SAME", "SPCVX", "SPCVY", "SPCVZ")}}
for m in list(find(e, "NADSPC")):
    m["SPECTRA"] = [{**zero, "ISPSRF": g, "IPTYP": 2, "IPSPZ": 1, "ISPTYP": k, "NSPS": -70, "SPCMN": 1e-3, "SPCMX": 1e4} for g in (104, 105) for k in (1, 2)]; m["NADSPC"] = 4
for m in find(e, "NSPCPR"): m["NSPCPR"] = 1
for m in find(e, "NTCPU"): m["NTCPU"] = 5000
(new / "eirene.input.json").write_text(json.dumps(e, indent=2))
ph = json.loads((src / "eirene_physics_model.input.json").read_text()); off = 0
for kind, b, f in (("ATOMS", "IBGKA", "FREACA"), ("MOLECULES", "IBGKM", "FREACM")):
    for s in ph["PHYSICS_MODEL"]["SPECIES_SPEC"][kind]["SPECIES"]:
        for r in s["REACTIONS"]:
            d2d2 = kind == "MOLECULES" and r[b] == 112
            if r[b] > 0 and (mode == "none" or mode == "no_d2d2" and d2d2 or mode == "only_d2d2" and not d2d2): r[f] = 1e-12; off += 1
assert off == {"all": 0, "no_d2d2": 1, "only_d2d2": 3, "none": 4}[mode], off
(new / "eirene_physics_model.input.json").write_text(json.dumps(ph, indent=2))
a = json.loads((src / "eirene_add_surfaces.input.json").read_text()); A = a["ADDITIONAL_SURFACES"]; assert A["NLIMI"] == 103
for s in json.loads((R / "shielded_kn2p5_nocoll/eirene_add_surfaces.input.json").read_text())["ADDITIONAL_SURFACES"]["SURFACES"]:
    if s["ILIM"] in (104, 105):
        s["P1"][:2], s["P2"][:2] = s["P2"][:2], s["P1"][:2]; A["SURFACES"].append({**s, "ILIIN": -2, "SURFMOD": "SURFMOD_2_TUNGSTEN_812K"})
A["NLIMI"] = 105; (new / "eirene_add_surfaces.input.json").write_text(json.dumps(a, indent=2))
t = (new / "b2mn.dat").read_text().split("\n"); k = 0
for i, l in enumerate(t):
    for key, v in (("'b2mndr_ntim'", its), ("'b2mndr_dtim'", "1.0e-12")):
        if l.lstrip().startswith(key): t[i] = f"{key}\t'{v}'"; k += 1
assert k == 2, k
(new / "b2mn.dat").write_text("\n".join(t)); (new / "fort.1").symlink_to("eirene.input.json")
for f in ("b2mn.dat", "b2fstati", "b2faveri", "user_data.input", "fort.13", "fort.33", "fort.34", "fort.35", *(p.name for p in new.glob("eirene*.json"))): shutil.copy(new / f, work)
for f in ("AMJUEL", "AMMONX", "HYDHEL", "METHANE", "H2VIBR", "SPUTER", "fort.21", "fort.22", "fort.1"):
    if (new / f).exists(): (work / f).symlink_to(Path("..") / f)
print("written", new, mode, "particles x", factor)
