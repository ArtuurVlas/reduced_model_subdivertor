"""First coupling test with EIRENE, small enough for the interactive session: a copy of shielded_kn2p5_nocoll in scratch.
Strata 8, 9: the inflow of gates 1, 2, absorbed at its first wall hit in the sub-divertor (test a of the gate interface note).
Stratum 6: gas returned through gate 1 to the plasma side (SORIFL 2000, test b). Other strata off.
Closed loop, open gates (they only count) and all plasma strata on:
  "open"   normal walls everywhere: the reference
  "loop"   sub-divertor walls and pump absorb D2 at its first hit, D atoms reflect and recombine as usual; strata 8, 9 = 1 unit of D2 returned through gates 1, 2
  "gate"   for a model with collisions: as "loop", but the gates take out D2 (from both sides) and let D through
  "open_coll"   as "open" with BGK collisions, iterated [iterations] times: reference for the model with collisions. Time step 1e-12 s: plasma frozen
  "loop_coll"   as "loop" with BGK collisions, [iterations] times: one round of coupling_iterate.py. The gas returned through the gates now has its real
           strength and temperature: env RETURN="molecules/s gate 1,gate 2,T1,T2"
env RATE=x: D2-D2 collision rate times x. With a frozen plasma the gas is linear but for these collisions, so this is the same as all sources and densities
times x. 1/14.18 (one metre of the 14.18 m torus) gives the density of this test on the full torus (not of the production run with that plasma: other walls and pump); written to <new folder>/rate.txt for coupling_iterate.py.
env RUN10=1: walls and pump of run10: all walls 812 K (EWALL -0.07), the pump is surface 103 (a plate in front of 58-65, seen from the front only) and takes 5 % of D2 and D; 58-65 are walls.
BAFFLE=0.5: the plate across the space (surface 74) half transparent as in run10; default 1 = not there, as in the test case and in our solver. Written to <new folder>/run10.txt.
PLASMA=run10 (with RUN10=1): also the plasma, gas puff, lower temperature limits and fixed 10 % reflection of run10. With RATE=1/14.18 this is run10 cut open to a straight slice, without
the plate, and with D2-D2 collisions only. TORUS=1: the full torus as in the production runs instead of the slice (then RATE=1).
REPEAT does nothing with PLASMA=run10 without collisions: the fixed reflection does not use ERMIN.
env START=<case> (with PLASMA=run10): start from the plasma that case ended with instead of that of run10.
env RESPOND="time step,iterations" (open_coll, loop_coll): the plasma answers, with so many repeats of the plasma equations per step (use 20). Particle source not tied to the change of the density
(b2srst_rf0 0, rf_neut(1) 1e-6, not eirene_mc_linearisation 0: that also changes momentum and heat), running mean of EIRENE's sources over 10 steps, one time step for all cells.
Without these up to 74 % of the gas fed in disappears in the plasma equations: 2026-12-27-responding-plasma.md. TALLY: steps between two printed balances (resco_reg in run.log).
env FLIP=1: gates turned round, so wldnm with its energy ewldm counts what comes down and -wldrm what goes up.
Usage: coupling_test_inputs.py <new folder> <particles per stratum> [open|loop|gate|open_coll|loop_coll] [iterations]; run it with coupling_test_run.csh. The original case is only read."""
import json, os, re, shutil, sys, copy
from pathlib import Path
R = Path("/data/leuven/380/vsc38070/solps-iter/runs/JT60SA_narrow_Donly"); src = R / "shielded_kn2p5_nocoll"
new, npts = Path(sys.argv[1]), int(sys.argv[2]); mode = sys.argv[3] if len(sys.argv) > 3 else "first"
if "/solps-iter/" in str(new.resolve()): sys.exit("not inside solps-iter")
rate = float(os.environ.get("RATE", 1)); assert 0 < rate <= 100        # 0 would mean 1 to EIRENE
new.mkdir(parents=True); (new / "rate.txt").write_text(repr(rate)); work = new / "b2mn.exe.dir"
for d in ("", "tracing", "output", "batch_av", "run_av"): (work / d).mkdir()
for f in [*src.glob("b2.*.parameters"), src / "b2mn.dat", src / "user_data.input", src / "b2fstati", src / "b2faveri", src / "mesh.extra", src / "input.dat", *src.glob("eirene_AMData.json"),
          src / "eirene_physics_model_nocollisions.input.json", *(src / f"fort.{i}" for i in (33, 34, 35))]:
    shutil.copy(f, new)
plasma10 = os.environ.get("PLASMA") == "run10"
if plasma10:
    for f in ("b2fstati", "b2faveri"): shutil.copy(R / "run10" / f, new)
    if os.environ.get("START"): shutil.copy(Path(os.environ["START"]) / "b2mn.exe.dir" / "b2fstate", new / "b2fstati")        # the plasma another case ended with
    for f, a, b, k in (("b2mn.dat", "_min'                      '0.5'", "_min'                      '0.1'", 4), ("b2.neutrals.parameters", "8.00E+20", "1.60E+22", 1)):
        s = (new / f).read_text(); assert s.count(a) == k, (f, s.count(a)); (new / f).write_text(s.replace(a, b))
for f in ("b2fgmtry", "b2fpardf", "b2frates"): shutil.copy((src if (src / f).exists() else R / "baserun") / f, work)
for f in ("AMJUEL", "AMMONX", "HYDHEL", "METHANE", "H2VIBR", "SPUTER", "PHOTON", "fort.21", "fort.22"): (new / f).symlink_to((src / f).resolve())

e = json.loads((src / "eirene.input.json").read_text())
def find(o, key):
    """Every dict that holds key, at any depth."""
    if isinstance(o, dict):
        if key in o: yield o
        for v in o.values(): yield from find(v, key)
    elif isinstance(o, list):
        for v in o: yield from find(v, key)
mods = next(m["SURFMODS"] for m in find(e, "SURFMODS")); name = lambda m: m["NAME"].strip()
S = next(find(e, "STRATA")); S["AMPTS"] = 1.0; st = {s["ISTRA"]: s for s in S["STRATA"]}
targets = [t for t in find(e, "NPTC") if "ITARG" in t]; assert len(targets) == 5 and sorted(st) == [6, 7, 8, 9]
model = lambda n: next(m for m in mods if name(m) == n)
run10 = bool(os.environ.get("RUN10")); baffle = float(os.environ.get("BAFFLE", 1)); PLATE = "SURFMOD_4_TUNGSTEN_PUMP_SMTRANS_812K"
if run10:
    for m in ("SURFMOD_2_TUNGSTEN_812K", "SURFMOD_3_TUNGSTEN_SMTRANS_812K", PLATE): model(m)["EWALL"] = -0.07
    model("SURFMOD_3_TUNGSTEN_SMTRANS_812K")["TRANSP"] = [baffle, baffle]; (new / "run10.txt").write_text(repr(baffle)); k = 0
    for c in model(PLATE)["CHANGES"]:
        if c["SPECIES"].strip() == "D2" and c["VARIABLE"].strip() == "RECYCT": c["VALUE"] = 0.95; k += 1
    assert k == 1
if plasma10:
    assert run10
    for m in find(e, "RINTEG"): m.update(RINTEG=0.1, EINTEG=0.1, ERCUT=0.1, ERMIN=0.1)
if os.environ.get("TORUS"):
    for m in find(e, "NLTRZ"): m.update(NLTRZ=False, NLTRA=True, ZAA=360.0)
hit = copy.deepcopy(model("SURFMOD_2_TUNGSTEN_812K")); hit["NAME"] = "SURFMOD_7_FIRSTHIT"; use = {}
if mode == "first":
    hit.update(RECYCF=0.0, RECYCT=0.0, CHANGES=[]); mods.append(hit); use = {"SURFMOD_2_TUNGSTEN_812K": hit["NAME"], "SURFMOD_4_TUNGSTEN_PUMP_SMTRANS_812K": hit["NAME"]}
    model("SURFMOD_5_GATE1")["RECYCT"] = model("SURFMOD_6_GATE2")["RECYCT"] = 0.0
    back = copy.deepcopy(st[8]); back.update(ISTRA=6, TXTSOU="*  6 : D2 returned through GATE1"); back["SUBSTRATA"][0]["SORIFL"] = 2000.0
    S["STRATA"][S["STRATA"].index(st[6])] = back
    particles = {6: npts, 7: 0, 8: npts, 9: npts, "targets": 0}
else:
    particles = {6: npts, 7: npts, 8: 0, 9: 0, "targets": npts}
flip = bool(os.environ.get("FLIP"))
if mode in ("loop", "gate", "loop_coll"):
    zero = lambda v: {"VARIABLE": v.ljust(8), "SPECIES": "D2".ljust(8), "VALUE": 0.0}
    hit["CHANGES"] = [zero("RECYCT"), zero("RECYCF")]
    pump = copy.deepcopy(model("SURFMOD_4_TUNGSTEN_PUMP_SMTRANS_812K")); pump["NAME"] = "SURFMOD_8_PUMP_FIRSTHIT"; changed = 0
    for c in pump["CHANGES"]:
        if c["SPECIES"].strip() == "D2" and c["VARIABLE"].strip() == "RECYCT": c["VALUE"] = 0.0; changed += 1
    assert changed == 1; mods.extend([hit, pump]); use = {"SURFMOD_2_TUNGSTEN_812K": hit["NAME"], "SURFMOD_4_TUNGSTEN_PUMP_SMTRANS_812K": pump["NAME"]}
    for k in (8, 9):        # towards the plasma: against the normal of the gate, so as in the original case when the gate is turned round
        particles[k] = npts
        if not flip: st[k]["SUBSTRATA"][0]["SORIFL"] = 2000.0
if mode == "gate":
    for n in ("SURFMOD_5_GATE1", "SURFMOD_6_GATE2"):
        model(n)["RECYCT"] = 0.0
        model(n)["CHANGES"] = [{"VARIABLE": v.ljust(8), "SPECIES": "D".ljust(8), "VALUE": 1.0} for v in ("TRANSP1", "TRANSP2")]
for s in S["STRATA"]: s["NPTS"] = particles[s["ISTRA"]]
share = {1: 1, 2: 2, 3: .2, 4: .5, 5: .1, 6: .1} if mode != "first" and not plasma10 else {5: .1, 6: .1, 3: .5} if plasma10 else {}        # most particles where most D2 comes from
for t in targets: t["NPTC"] = int(particles["targets"] * share.get(t["ITARG"], 1))
st6 = next(s for s in S["STRATA"] if s["ISTRA"] == 6); st6["NPTS"] = int(st6["NPTS"] * share.get(6, 1))
if mode != "first":
    # Never without a collision reaction when the plasma matters: EIRENE then keeps one ion temperature for all 5 background species
    # (NPLSTI = 1, read_json.F 2412-2434) and the empty ones spoil D+ (half the D hits). So: D2-D2 always there, rate 1e-12 for "no collisions".
    coll = "eirene_physics_model_collisions.input.json"; ph = json.loads((R / "shielded_kn2p5_coll" / coll).read_text()); spec = ph["PHYSICS_MODEL"]["SPECIES_SPEC"]; k = 0
    d, m2 = spec["ATOMS"]["SPECIES"][0], spec["MOLECULES"]["SPECIES"][0]
    assert d["REACTIONS"].pop(0)["IBGKA"] == 111 and m2["REACTIONS"][0]["IBGKM"] == 112; d["NRCA"] -= 1         # D-D collisions out: not in the model either
    m2["REACTIONS"][0]["FREACM"] = 1e-12 if mode not in ("open_coll", "loop_coll") else rate
    for f in (new, work): (f / coll).write_text(json.dumps(ph, indent=2))
    for m in find(e, "INCLUDE"):
        if m["INCLUDE"] == "eirene_physics_model_nocollisions.input.json": m["INCLUDE"] = coll; k += 1
    assert k == 1
if mode == "loop_coll":
    back = [float(x) for x in os.environ["RETURN"].split(",")]; f = new / "b2.neutrals.parameters"; t = f.read_text(); old = "3.5815E+21,   2.3414E+21"; assert t.count(old) == 1
    f.write_text(t.replace(old, "%.4E,   %.4E" % (2 * back[0], 2 * back[1])))        # atoms/s
    for k, T in zip((8, 9), back[2:]): st[k]["SORENI"] = T / 11604.518
if mode in ("open_coll", "loop_coll"):
    for m in find(e, "NSPCPR"): m["NSPCPR"] = 0
    t = (new / "b2mn.dat").read_text().split("\n"); k = 0
    for i, l in enumerate(t):
        for key, v in (("'b2mndr_ntim'", sys.argv[4]), ("'b2mndr_dtim'", "1.0e-12")):
            if l.lstrip().startswith(key): t[i] = f"{key}\t'{v}'"; k += 1
    assert k == 2, k
    if os.environ.get("RESPOND"):        # the plasma answers (it was frozen twice: time step and b2news_no_solve); iterations and source scaling keep the particle balance
        dt, inner = os.environ["RESPOND"].split(","); want = {"b2mndr_dtim": dt, "b2mndt_nstg2": inner, "eirene_ank_mods": "0", "b2mndt_var_style": "0", "b2srst_rf0": "0.0", "eirene_underrelax": "10", "b2mndr_tally": os.environ.get("TALLY", "10"), "b2news_no_solve": "0"}
        t = [l for l in t if not any(l.lstrip().startswith(f"'{key}'") for key in want)] + [f"'{key}'\t'{v}'" for key, v in want.items()]
        f = new / "b2.neutrals.parameters"; q, k = re.subn(r"(?im)^(\s*rf_neut\s*=\s*)[^,]+,", r"\g<1>1.00E-06,", f.read_text()); assert k == 1, k; f.write_text(q)
    (new / "b2mn.dat").write_text("\n".join(t) + "\n")
if flip:        # energy spectrum of the D2 at the gates, printed in run.log every iteration: what comes down counts positive, what goes up negative (escape.F 402)
    for m in find(e, "SPECTRA"):
        zero = {k: 0 if isinstance(v, int) else 0.0 for k, v in m["SPECTRA"][0].items()}
        m["SPECTRA"] = [{**zero, "ISPSRF": g, "IPTYP": 2, "IPSPZ": 1, "ISPTYP": k, "NSPS": -70, "SPCMN": 1e-3, "SPCMX": 1e4} for g in (104, 105) for k in (1, 2)]; m["NADSPC"] = 4
    for m in find(e, "NSPCPR"): m["NSPCPR"] = 1
# EIRENE gives the plasma strata fixed seeds (ITARG * 1001, eirmod_infcop.F). REPEAT=1, 2, ...: ERMIN 0.3 % higher per step, so the histories run apart
for m in find(e, "ERMIN"): m["ERMIN"] *= 1 + 3e-3 * int(os.environ.get("REPEAT", 0)); ermin = m["ERMIN"]
(new / "eirene.input.json").write_text(json.dumps(e, indent=2))
a = json.loads((src / "eirene_add_surfaces.input.json").read_text()); n = 0
for s in a["ADDITIONAL_SURFACES"]["SURFACES"]:
    if run10 and 58 <= s["ILIM"] <= 65: s["SURFMOD"] = "SURFMOD_2_TUNGSTEN_812K"
    if run10 and s["ILIM"] == 103: assert s["SURFMOD"].strip() == PLATE; s.update(ILIIN=1, ILSIDE=3, SURFMOD=use.get(PLATE, PLATE))
    if 39 <= s["ILIM"] <= 73 or 75 <= s["ILIM"] <= 81 or 89 <= s["ILIM"] <= 102: s["SURFMOD"] = use.get(s["SURFMOD"].strip(), s["SURFMOD"]); n += 1
    if s["ILIM"] in (104, 105) and mode in ("open", "loop", "open_coll", "loop_coll"): s["ILIIN"] = -2         # open, counts both directions
    if s["ILIM"] in (104, 105) and flip: s["P1"][:2], s["P2"][:2] = s["P2"][:2], s["P1"][:2]         # wldnm and its energy ewldm then count what comes down; z stays, else the gate is never hit
assert n == 56, n
(new / "eirene_add_surfaces.input.json").write_text(json.dumps(a, indent=2)); (new / "fort.1").symlink_to("eirene.input.json")
for f in ("b2mn.dat", "b2fstati", "b2faveri", "user_data.input", "fort.33", "fort.34", "fort.35", *(p.name for p in new.glob("eirene*.json"))): shutil.copy(new / f, work)
for f in ("AMJUEL", "AMMONX", "HYDHEL", "METHANE", "H2VIBR", "SPUTER", "fort.21", "fort.22", "fort.1"): (work / f).symlink_to(Path("..") / f)
print("written", new, mode, particles, "ERMIN", ermin)
