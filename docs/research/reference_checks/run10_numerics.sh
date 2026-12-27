# one copy of run10 in scratch with other numerics: leak1.sh <name> <cores> <steps> <time step> <switch=value> ...
cd /vsc-hard-mounts/leuven-data/380/vsc38070/reduced_model_subdivertor/.worktrees/collision-research/docs/research/reference_checks
N=/scratch/leuven/380/vsc38070/coupling_test/leak/$1; c=$2; nt=$3; dt=$4; shift 4
( source /tmp/claude-2538070/env.sh; python3 real_case_inputs.py run10 $N all 1 12 ) || exit 1
for f in $N/b2mn.dat $N/b2mn.exe.dir/b2mn.dat; do
 sed -i "s/^'b2mndr_ntim'.*/'b2mndr_ntim'\t'$nt'/; s/^'b2mndr_dtim'.*/'b2mndr_dtim'\t'$dt'/" $f
 for s in "$@"; do k=${s%%=*}; v=${s#*=}; if grep -q "^'$k'" $f; then sed -i "s/^'$k'.*/'$k'\t'$v'/" $f; else printf "'%s'\t'%s'\n" $k $v >> $f; fi; done; done
tail -n 4 $N/b2mn.dat
CASE=$N NP=${NP:-2} taskset -c $c tcsh coupling_test_run.csh > $N.txt 2>&1; tail -n 1 $N.txt
