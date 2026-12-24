#!/bin/bash
# Independent pairs "EIRENE alone with collisions" / "EIRENE + our solver", to get an honest error bar. EIRENE's plasma strata start every iteration with the same
# random numbers, so more iterations do not lower the noise: more particles and other histories (REPEAT) do. Both start from a converged collision background.
# Usage: coupling_repeats.sh <new folder> <repeats> <particles> <iterations> <processes> <env of the solver> <converged open_coll case> <converged round of coupling_iterate.sh>
H=$(dirname "$(readlink -f "$0")"); F=$1; mkdir "$F" || exit 1
run() { (CASE=$1 NP=$2 exec tcsh "$H/coupling_test_run.csh") > "$1.txt" 2>&1 & p=$!; bash "$H/coupling_snapshots.sh" "$1" $p; wait $p; }
eirene() { (module purge; module load matplotlib/3.10.9-gfbf-2026.1 SciPy-bundle/2026.05-gfbf-2026.1; python3 "$@") 2>/dev/null; }
for k in $(seq 1 "$2"); do
  REPEAT=$((k + 10)) python3 "$H/coupling_test_inputs.py" "$F/open$k" "$3" open_coll "$4" > /dev/null || exit 1; cp "$7/b2mn.exe.dir/fort.13" "$F/open$k/b2mn.exe.dir/"; run "$F/open$k" "$5"
  FLIP=1 RETURN=$(cat "$8/return.txt") REPEAT=$((k + 10)) python3 "$H/coupling_test_inputs.py" "$F/loop$k" "$3" loop_coll "$4" > /dev/null || exit 1; cp "$8/b2mn.exe.dir/fort.13" "$F/loop$k/b2mn.exe.dir/"; run "$F/loop$k" "$5"
  echo "pair $k"; eirene "$H/coupling_below_gates.py" eirene "$F/open$k" 2; eirene "$H/coupling_iterate.py" eirene "$F/loop$k" 2
  (source "$6"; OMP_NUM_THREADS=1 python3 "$H/coupling_iterate.py" model "$F/loop$k")
done
