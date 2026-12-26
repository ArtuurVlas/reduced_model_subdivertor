#!/bin/bash
# One EIRENE run of coupling_test_inputs.py with the walls and pump of run10 (RUN10=1) and a snapshot of every iteration; cores 20-22, no Slurm.
# Usage: [RATE= BAFFLE= REPEAT= RETURN=] run10_run.sh <new folder> <particles> <open_coll|loop_coll> <iterations> [folder whose fort.13 (collision background) to start from]
H=$(dirname "$(readlink -f "$0")"); export RUN10=1 FLIP=1
python3 "$H/coupling_test_inputs.py" "$1" "$2" "$3" "$4" > "$1.inputs" || exit 1
[ -n "$5" ] && cp "$5/b2mn.exe.dir/fort.13" "$1/b2mn.exe.dir/"
(CASE=$1 NP=${NP:-3} exec taskset -c ${CORES:-20-22} tcsh "$H/coupling_test_run.csh") > "$1.txt" 2>&1 & p=$!
bash "$H/coupling_snapshots.sh" "$1" $p; wait $p
