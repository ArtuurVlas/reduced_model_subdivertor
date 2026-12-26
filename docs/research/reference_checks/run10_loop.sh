#!/bin/bash
# EIRENE alone against EIRENE + our solver with the walls (812 K) and pump (surface 103, 5 %) of run10. Local processes on cores 20-22, no Slurm. RATE: coupling_test_inputs.py.
# PLASMA=run10: also the plasma of run10. An open0 that is there already is used.
# Usage: RATE=x run10_loop.sh <new folder> <pairs> <"flux1,flux2,T1,T2" first guess> <env of the solver>
H=$(dirname "$(readlink -f "$0")"); F=$1; mkdir -p "$F"; export RUN10=1 COLLISIONS=eirene; E=$4; P=300000; R=${ROUNDS:-3}; [ "$PLASMA" = run10 ] && R=${ROUNDS:-5}
reader() { (module purge; module load matplotlib/3.10.9-gfbf-2026.1 SciPy-bundle/2026.05-gfbf-2026.1; taskset -c 20 python3 "$@") 2>/dev/null; }
model() { (source "$E"; OMP_NUM_THREADS=3 taskset -c 20-22 python3 "$H/coupling_iterate.py" model "$1"); }
[ -d "$F/open0" ] || bash "$H/run10_run.sh" "$F/open0" 60000 open_coll 10 || exit 1
START=$3 taskset -c 20-22 bash "$H/coupling_iterate.sh" "$F/iter" $R 60000 8 3 "$E" > "$F/iter.txt" 2>&1 || exit 1
for k in $(seq 1 "$2"); do
  REPEAT=$((k + 10)) bash "$H/run10_run.sh" "$F/open$k" $P open_coll 5 "$F/open0"
  echo "pair $k, EIRENE alone"; reader "$H/run10_balance.py" 2 "$F/open$k"
  REPEAT=$((k + 10)) RETURN=$(cat "$F/iter/r$R/return.txt") bash "$H/run10_run.sh" "$F/loop$k" $P loop_coll 5 "$F/iter/r$R"
  echo "pair $k, loop"; reader "$H/coupling_iterate.py" eirene "$F/loop$k" 2; model "$F/loop$k"; mv "$F/loop$k/return.txt" "$F/loop$k/return_eirene.txt"
  echo "   the same input, no collisions below the gates"; COLLISIONS=none model "$F/loop$k"; mv "$F/loop$k/return.txt" "$F/loop$k/return_none.txt"
done
echo done
