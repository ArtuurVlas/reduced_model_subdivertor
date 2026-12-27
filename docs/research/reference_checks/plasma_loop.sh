#!/bin/bash
# Closed loop with a plasma that responds: SOLPS above the gates, collisions/dvm.py below them. No Slurm.
# One block: (1) SOLPS, <steps> time steps with the gas returned at the gates fixed; (2) that plasma frozen, EIRENE prints its trajectories (gate_trace.sh); (3) our solver on the D2 made below and coming down;
# (4) new returned gas. In a steady plasma pumped = puff + core, so the solver's answer is scaled to that: returned x (needed / pumped). Block by block with the returned gas as it is, the loop would close by the
# pumped share only, 5 % per block. The balance of the plasma must close for this (RESPOND, coupling_test_inputs.py): check resco_reg with balance_follow.sh.
# Usage: CORES=7,8 [COLLISIONS=real|eirene] plasma_loop.sh <new folder> <blocks> <steps per block> <case to start from (b2fstate, fort.13)> <first guess "molecules/s gate 1,gate 2,T1,T2"> <env of the solver>
H=$(dirname "$(readlink -f "$0")"); F=$1; steps=$3; start=$4; ret=$5; CORES=${CORES:-7,8}; export RUN10=1 FLIP=1 PLASMA=run10 RATE=0.070522; mkdir "$F" || exit 1
np=$(python3 -c "import sys; print(sum(int(b or a) - int(a) + 1 for a, _, b in (x.partition('-') for x in sys.argv[1].split(','))))" "$CORES"); one=${CORES%%[,-]*}
for k in $(seq 1 "$2"); do
  p=$F/plasma$k; t=$F/trace$k; echo "block $k, returned $ret, $(date +%H:%M)"
  START=$start RETURN=$ret RESPOND=1.0e-4,20 TALLY=1 python3 "$H/coupling_test_inputs.py" "$p" 2000 loop_coll "$steps" > "$p.inputs" || exit 1
  cp "$start/b2mn.exe.dir/fort.13" "$p/b2mn.exe.dir/"
  CASE=$p NP=$np taskset -c "$CORES" tcsh "$H/coupling_test_run.csh" > "$p.txt" 2>&1; [ -s "$p/b2mn.exe.dir/b2fplasma" ] || { echo "SOLPS did not finish"; exit 1; }
  bash "$H/balance_follow.sh" "$p"
  START=$p RETURN=$ret REPEAT=$((k + 20)) CORE=$one bash "$H/gate_trace.sh" "$t" "${TRACED:-30000}" loop_coll 4 "$p" || exit 1
  (module purge; module load matplotlib/3.10.9-gfbf-2026.1 SciPy-bundle/2026.05-gfbf-2026.1; taskset -c "$one" python3 "$H/coupling_iterate.py" eirene "$t" 1) 2>/dev/null || exit 1
  (source "$6"; COLLISIONS=${COLLISIONS:-real} INFLOW=measured TOL=1e-5 OMP_NUM_THREADS=$np taskset -c "$CORES" python3 "$H/coupling_iterate.py" model "$t") || exit 1
  ret=$(cd "$H" && source "$6" > /dev/null && python3 - "$t" <<'P'
import glob, json, sys
from gate_flow import tallies
c = sys.argv[1]; m = json.load(open(c + "/model.json")); f = [tallies(x)["wldna(0)"][102] for x in sorted(glob.glob(c + "/snap/fort.44.*"))[1:]]
need = (1.6e22 + 1.88e21 - .05 * sum(f) / len(f)) / 2        # D2/s: puff and core of run10, less the D atoms the pump takes itself (5 % of those that hit it)
s = need / m["pumped"]; print("%.5e,%.5e,%.1f,%.1f" % (*(s * r for r in m["returned"]), *m["T"])); print("pumped %.4g of the %.4g D2/s fed in: returned gas x %.4f; share pumped %.4f, density below %.4g" % (m["pumped"], need, s, m["share"], m["density"]), file=sys.stderr)
P
) || exit 1
  start=$p
done; echo "done; next returned $ret"
