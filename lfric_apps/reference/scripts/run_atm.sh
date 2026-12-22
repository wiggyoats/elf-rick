#!/bin/bash
# Runs the Fortran lfric_atm in reference/atm/<name>: log to fortran_run.log,
# checksums to lfric_atm-checksums.txt.  run_atm.sh <name> [binary] [nproc]
source "$(dirname "$0")/env.sh"
name=${1:?case name}; bin=${2:-$R/install/lfric_atm.fast-debug}; np=${3:-1}
cd "$R/atm/$name" || exit 1
export LD_LIBRARY_PATH=$R/install/yaxt/lib:$R/install/shumlib/lib:$LD_LIBRARY_PATH
export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
if [ "$np" = 1 ]; then "$bin" configuration.nml > fortran_run.log 2>&1
elif [ "$np" -le 8 ]; then mpirun -n "$np" "$bin" configuration.nml > fortran_run.log 2>&1
else  # (more processes than cores: Open MPI wants to be told, and they give up the processor while they wait)
  OMPI_MCA_mpi_yield_when_idle=1 nice -n 19 mpirun --oversubscribe --bind-to none -n "$np" "$bin" configuration.nml > fortran_run.log 2>&1
fi
rc=$?; tail -1 fortran_run.log; exit $rc
