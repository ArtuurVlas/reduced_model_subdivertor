#!/bin/bash
# EIRENE alone against EIRENE + our solver at the real density (user, 2026-12-25: "yes, repeat the EIRENE comparison at the real density"). Local processes only, no Slurm.
# Usage: density_loop.sh <name> <rate> <"flux1,flux2,T1,T2" first guess>. RATE: see coupling_test_inputs.py.
cd /vsc-hard-mounts/leuven-data/380/vsc38070/reduced_model_subdivertor/.worktrees/collision-research || exit 1
E=/scratch/leuven/380/vsc38070/claude_keep/env.sh; R=docs/research/reference_checks; T=/scratch/leuven/380/vsc38070/coupling_test/$1; mkdir "$T" || exit 1
export RATE=$2 COLLISIONS=eirene
# EIRENE alone, short: settles the collision background, from that of the dense case
python3 $R/coupling_test_inputs.py $T/open0 60000 open_coll 10 > $T/open0.inputs || exit 1
cp /scratch/leuven/380/vsc38070/coupling_test/open_coll/b2mn.exe.dir/fort.13 $T/open0/b2mn.exe.dir/
CASE=$T/open0 NP=4 tcsh $R/coupling_test_run.csh > $T/open0.txt 2>&1
START=$3 bash $R/coupling_iterate.sh $T/iter 3 60000 8 4 $E > $T/iter.txt 2>&1 || exit 1
bash $R/coupling_repeats.sh $T/rep 3 300000 6 4 $E $T/open0 $T/iter/r3 > $T/rep.txt 2>&1 || exit 1
export COLLISIONS=real
START=$(cat $T/iter/r3/return.txt) bash $R/coupling_iterate.sh $T/iter_real 2 60000 8 4 $E > $T/iter_real.txt 2>&1 || exit 1
bash $R/coupling_repeats_loop.sh $T/rep_real 3 300000 6 4 $E $T/iter_real/r2/b2mn.exe.dir "$(cat $T/iter_real/r2/return.txt)" > $T/rep_real.txt 2>&1
echo done >> $T/rep_real.txt
