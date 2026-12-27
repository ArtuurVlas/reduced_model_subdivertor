#!/bin/bash
# The closed loop of coupling_iterate.sh with the measured inflow at the gates: EIRENE prints its trajectories in every round (gate_trace.sh), our solver takes the D2 coming down molecule by molecule. One core (22), no Slurm.
# Every round has its own random numbers (REPEAT), so once the exchange has settled the rounds are repeats. The solver also runs with the old inflow (even, straight down) on the same round, for comparison only.
# CORE: processor core (22); INFLOWS: of the solver, "measured" alone saves time; COLLISIONS=real, TOL=1e-5: standard model below the gates.
# Usage: [RATE= PLASMA= CORE= INFLOWS= COLLISIONS= TOL=] gate_loop.sh <new folder> <rounds> <particles> <iterations per round> <folder whose fort.13 to start from> <first guess "molecules/s gate 1,gate 2,T1,T2"> <env of the solver>
H=$(dirname "$(readlink -f "$0")"); F=$1; ret=$6; start=$5; mkdir "$F" || exit 1
for k in $(seq 1 "$2"); do
  c=$F/r$k; echo "round $k, returned $ret, $(date +%H:%M)"
  RETURN=$ret REPEAT=$((k + 20)) bash "$H/gate_trace.sh" "$c" "$3" loop_coll "$4" "$start" || exit 1
  (module purge; module load matplotlib/3.10.9-gfbf-2026.1 SciPy-bundle/2026.05-gfbf-2026.1; taskset -c ${CORE:-22} python3 "$H/coupling_iterate.py" eirene "$c" 1) 2>/dev/null || exit 1
  for i in ${INFLOWS:-even measured}; do echo "inflow $i"; (source "$7"; INFLOW=$i OMP_NUM_THREADS=1 taskset -c ${CORE:-22} python3 "$H/coupling_iterate.py" model "$c") || exit 1; done        # measured last: its return.txt counts
  ret=$(cat "$c/return.txt"); start=$c
done; echo done
