"""First coupling test with EIRENE, small enough for the interactive session: a copy of shielded_kn2p5_nocoll in scratch.
Strata 8, 9: the inflow of gates 1, 2, absorbed at its first wall hit in the sub-divertor (test a of the gate interface note).
Stratum 6: gas returned through gate 1 to the plasma side (SORIFL 2000, test b). Other strata off.
Usage: coupling_test_inputs.py <new folder> <particles per stratum>; run it with coupling_test_run.csh. The original case is only read."""
import json, shutil, sys, copy
from pathlib import Path
R = Path("/data/leuven/380/vsc38070/solps-iter/runs/JT60SA_narrow_Donly"); src = R / "shielded_kn2p5_nocoll"
new, npts = Path(sys.argv[1]), int(sys.argv[2])
if "/solps-iter/" in str(new.resolve()): sys.exit("not inside solps-iter")
new.mkdir(parents=True); work = new / "b2mn.exe.dir"
for d in ("", "tracing", "output", "batch_av", "run_av"): (work / d).mkdir()
for f in [*src.glob("b2.*.parameters"), src / "b2mn.dat", src / "user_data.input", src / "b2fstati", src / "b2faveri", src / "mesh.extra", src / "input.dat", *src.glob("eirene_AMData.json"),
          src / "eirene_physics_model_nocollisions.input.json", *(src / f"fort.{i}" for i in (33, 34, 35))]:
    shutil.copy(f, new)
for f in ("b2fgmtry", "b2fpardf", "b2frates"): shutil.copy((src if (src / f).exists() else R / "baserun") / f, work)
for f in ("AMJUEL", "AMMONX", "HYDHEL", "METHANE", "H2VIBR", "SPUTER", "PHOTON", "fort.21", "fort.22"): (new / f).symlink_to((src / f).resolve())

e = json.loads((src / "eirene.input.json").read_text()); changed = []
def find(o, key):
    """Every dict that holds key, at any depth."""
    if isinstance(o, dict):
        if key in o: yield o
        for v in o.values(): yield from find(v, key)
    elif isinstance(o, list):
        for v in o: yield from find(v, key)
mods = next(m["SURFMODS"] for m in find(e, "SURFMODS")); name = lambda m: m["NAME"].strip()
hit = copy.deepcopy(next(m for m in mods if name(m) == "SURFMOD_2_TUNGSTEN_812K")); hit.update(NAME="SURFMOD_7_FIRSTHIT", RECYCF=0.0, RECYCT=0.0, CHANGES=[]); mods.append(hit)
for m in mods:
    if name(m) in ("SURFMOD_5_GATE1", "SURFMOD_6_GATE2"): m["RECYCT"] = 0.0
S = next(find(e, "STRATA")); S["AMPTS"] = 1.0; st = {s["ISTRA"]: s for s in S["STRATA"]}
back = copy.deepcopy(st[8]); back.update(ISTRA=6, TXTSOU="*  6 : D2 returned through GATE1"); back["SUBSTRATA"][0]["SORIFL"] = 2000.0
S["STRATA"][S["STRATA"].index(st[6])] = back
for s in S["STRATA"]: s["NPTS"] = 0 if s["ISTRA"] == 7 else npts
for t in find(e, "NPTC"): t["NPTC"] = 0; changed.append(1)
assert len(changed) == 5 and [s["ISTRA"] for s in S["STRATA"]] == [6, 7, 8, 9]
(new / "eirene.input.json").write_text(json.dumps(e, indent=2))
a = json.loads((src / "eirene_add_surfaces.input.json").read_text()); n = 0
for s in a["ADDITIONAL_SURFACES"]["SURFACES"]:
    if 39 <= s["ILIM"] <= 73 or 75 <= s["ILIM"] <= 81 or 89 <= s["ILIM"] <= 102: s["SURFMOD"] = "SURFMOD_7_FIRSTHIT"; n += 1
assert n == 56, n
(new / "eirene_add_surfaces.input.json").write_text(json.dumps(a, indent=2)); (new / "fort.1").symlink_to("eirene.input.json")
for f in ("b2mn.dat", "b2fstati", "b2faveri", "user_data.input", "fort.33", "fort.34", "fort.35", *(p.name for p in new.glob("eirene*.json"))): shutil.copy(new / f, work)
for f in ("AMJUEL", "AMMONX", "HYDHEL", "METHANE", "H2VIBR", "SPUTER", "fort.21", "fort.22", "fort.1"): (work / f).symlink_to(Path("..") / f)
print("written", new, "absorbing walls", n)
