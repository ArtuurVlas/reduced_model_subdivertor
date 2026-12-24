# Runs the case in $CASE (made by coupling_test_inputs.py) on this node with $NP local processes; no Slurm (hydra starts them with fork).
cd /data/leuven/380/vsc38070/solps-iter
source setup.csh >& /dev/null
if ("$COMPILER" != ifort64) exit 1
setenv I_MPI_HYDRA_BOOTSTRAP fork
setenv I_MPI_FABRICS shm        # one node: no network card needed
setenv OMP_NUM_THREADS 1
set exe=/data/leuven/380/vsc38070/solps-iter/modules/B2.5/builds/couple_SOLPS-ITER.LEUVEN-WICE.ifort64.mpi/b2mn.exe
cd $CASE/b2mn.exe.dir || exit 1
which mpirun
mpirun -version | head -1
time mpirun -np $NP $exe >& ../run.log
