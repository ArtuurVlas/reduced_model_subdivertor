#!/bin/bash
# Only the coupled side of coupling_repeats.sh again, with another returned flow and the same histories (REPEAT = 11, 12, ...), to hold against the EIRENE-alone runs made there.
# Usage: coupling_repeats_loop.sh <new folder> <repeats> <particles> <iterations> <processes> <env of the solver> <folder with fort.13> <"flux1,flux2,T1,T2">
H=$(dirname "$(readlink -f "$0")"); F=$1; mkdir "$F" || exit 1; ret=$8
for k in $(seq 1 "$2"); do
  c=$F/loop$k
  FLIP=1 RETURN=$ret REPEAT=$((k + 10)) python3 "$H/coupling_test_inputs.py" "$c" "$3" loop_coll "$4" > "$F/inputs$k.txt" || exit 1
  cp "$7/fort.13" "$c/b2mn.exe.dir/"
  (CASE=$c NP=$5 exec tcsh "$H/coupling_test_run.csh") > "$F/loop$k.txt" 2>&1 & p=$!
  bash "$H/coupling_snapshots.sh" "$c" $p; wait $p
  echo "loop $k, returned $ret"
  (module purge; module load matplotlib/3.10.9-gfbf-2026.1 SciPy-bundle/2026.05-gfbf-2026.1; python3 "$H/coupling_iterate.py" eirene "$c" 2) 2>/dev/null || exit 1
  (source "$6"; OMP_NUM_THREADS=1 python3 "$H/coupling_iterate.py" model "$c") || exit 1
  [ "$k" = 1 ] && [ -n "$FOLLOW" ] && ret=$(cat "$c/return.txt")
done
