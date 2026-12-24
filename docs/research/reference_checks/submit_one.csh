# folder in $RUNFOLDER, not as an argument: setup.csh takes arguments as the compiler
cd /data/leuven/380/vsc38070/solps-iter
source setup.csh >& /dev/null
echo "compiler $COMPILER  mpirun `which mpirun`"
if ("$COMPILER" != ifort64) exit 1
if (! -x "`which mpirun`") exit 1
if (! -x modules/B2.5/builds/couple_SOLPS-ITER.LEUVEN-WICE.ifort64.mpi/b2mn.exe) exit 1
cd runs/JT60SA_narrow_Donly/$RUNFOLDER || exit 1
unsetenv RUNFOLDER
sbatch SLURM_cpld.leuven
