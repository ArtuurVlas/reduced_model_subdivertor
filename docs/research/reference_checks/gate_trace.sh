#!/bin/bash
# As run10_run.sh, but EIRENE also prints its trajectories, so that every D2 that crosses a gate is known with place, direction and energy (gate_trace.c writes them to <folder>/gate.bin).
# Input files only: TRCHST, I1TRC, I2TRC; ISYPLT < 0 leaves out all events but surfaces. One process, core 22, no Slurm.
# Usage: [RATE= PLASMA= RETURN= ...] gate_trace.sh <new folder> <particles> <open_coll|loop_coll> <iterations> <folder whose fort.13 (collision background) to start from>
H=$(dirname "$(readlink -f "$0")"); export RUN10=1 FLIP=1
python3 "$H/coupling_test_inputs.py" "$1" "$2" "$3" "$4" > "$1.inputs" || exit 1
N=$(cd "$1" && pwd); cp "$5/b2mn.exe.dir/fort.13" "$N/b2mn.exe.dir/"; gcc -O3 "$H/gate_trace.c" -o "$N/gate_trace" || exit 1
python3 - "$N" <<'P' || exit 1
import json, sys
from pathlib import Path
def find(o, key):
    if isinstance(o, dict):
        if key in o: yield o
        for v in o.values(): yield from find(v, key)
    elif isinstance(o, list):
        for v in o: yield from find(v, key)
for d in (Path(sys.argv[1]), Path(sys.argv[1]) / "b2mn.exe.dir"):
    e = json.loads((d / "eirene.input.json").read_text()); a, b = list(find(e, "TRCHST")), list(find(e, "I1TRC")); assert len(a) == len(b) == 1
    a[0]["TRCHST"] = True; b[0].update(I1TRC=1, I2TRC=2000000000, ISYPLT=[-1, -2, -3, -5, -6, -16, -17, -19]); (d / "eirene.input.json").write_text(json.dumps(e, indent=2))
P
# Unit 6 of EIRENE goes to a named pipe with buffering (FORT6, FORT_BUFFERED of the Intel library); line by line through mpirun it is many times slower.
mkfifo "$N/pipe"; sed 's/^setenv OMP_NUM_THREADS.*/setenv OMP_NUM_THREADS 1\nsetenv FORT_BUFFERED true\nsetenv FORT6 $CASE\/pipe/; s/^time mpirun.*/$CASE\/gate_trace $CASE\/gate.bin < $CASE\/pipe > $CASE\/run.log \&\ntime mpirun -np 1 $exe >\& $CASE\/run.err\nwait/' "$H/coupling_test_run.csh" > "$N/run.csh"; grep -q gate.bin "$N/run.csh" || exit 1
(CASE=$N exec taskset -c ${CORE:-22} tcsh "$N/run.csh") > "$N/run.txt" 2>&1 & p=$!
bash "$H/coupling_snapshots.sh" "$N" $p; wait $p; ls -la "$N/gate.bin"; tail -2 "$N/run.txt"; tail -1 "$N/run.log"
