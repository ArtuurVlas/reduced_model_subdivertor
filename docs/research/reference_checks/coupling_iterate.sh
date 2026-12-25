#!/bin/bash
# EIRENE <-> collision model, round after round (coupling_iterate.py). No Slurm. Usage: coupling_iterate.sh <new folder> <rounds> <particles> <iterations per round> <processes> <env of the solver>
# COLLISIONS=real: real D2 below the gates instead of the collisions of EIRENE.
# First guess START="molecules/s gate 1,gate 2,T1,T2". EIRENE's collision background goes from one round to the next (fort.13).
H=$(dirname "$(readlink -f "$0")"); F=$1; ret=${START:-2e21,1.5e21,350,350}; mkdir "$F" || exit 1
for k in $(seq 1 "$2"); do
  c=$F/r$k
  FLIP=1 RETURN=$ret REPEAT=$k python3 "$H/coupling_test_inputs.py" "$c" "$3" loop_coll "$4" > "$F/inputs$k.txt" || exit 1
  [ "$k" -gt 1 ] && cp "$F/r$((k-1))/b2mn.exe.dir/fort.13" "$c/b2mn.exe.dir/"
  (CASE=$c NP=$5 exec tcsh "$H/coupling_test_run.csh") > "$F/run$k.txt" 2>&1 & p=$!
  bash "$H/coupling_snapshots.sh" "$c" $p; wait $p
  echo "round $k, returned $ret"
  (module purge; module load matplotlib/3.10.9-gfbf-2026.1 SciPy-bundle/2026.05-gfbf-2026.1; python3 "$H/coupling_iterate.py" eirene "$c" $(($4 / 2))) 2>/dev/null || exit 1
  (source "$6"; OMP_NUM_THREADS=1 python3 "$H/coupling_iterate.py" model "$c") || exit 1
  ret=$(cat "$c/return.txt")
done
