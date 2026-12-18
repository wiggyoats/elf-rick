#!/bin/bash
# Builds the unmodified Fortran lfric_atm on a stock Ubuntu 24.04 machine (gfortran 13, OpenMPI 4,
# system MPI NetCDF/HDF5) against the parallel-NetCDF XIOS in src/xios-par.  Like build_lfric_atm.sh
# but with portable paths.  Needs install/yaxt, install/shumlib and venv (psyclone==3.3.1, rose_picker 2026.07.1, pyyaml, jinja2).
# Result: install/lfric_atm.cloud.   Override: JOBS (default 2), NC_MPI, H5_MPI.
source "$(dirname "$0")/env.sh"
JOBS=${JOBS:-2}
NC_MPI=${NC_MPI:-/usr/lib/x86_64-linux-gnu/netcdf/mpi}
H5_MPI=${H5_MPI:-/usr/lib/x86_64-linux-gnu/hdf5/openmpi}
export FFLAGS="$MPI_INC -I$R/src/xios-par/inc -I$R/install/yaxt/include -I$R/install/shumlib/include -I/usr/include"
export LDFLAGS="-L$R/src/xios-par/lib -L$NC_MPI -L$H5_MPI -L$R/install/yaxt/lib -L$R/install/shumlib/lib \
 -Wl,-rpath,$NC_MPI -Wl,-rpath,$H5_MPI -Wl,-rpath,$R/install/yaxt/lib -Wl,-rpath,$R/install/shumlib/lib"
export LD_LIBRARY_PATH=$R/install/shumlib/lib:$LD_LIBRARY_PATH
cd "$R/src/lfric_apps/applications/lfric_atm" || exit 1
make build -j "$JOBS" PSYCLONE_TRANSFORMATION=minimum \
     CORE_ROOT_DIR="$R/src/lfric_core" APPS_ROOT_DIR="$R/src/lfric_apps" "$@" || exit 1
mkdir -p "$R/install"
cp bin/lfric_atm "$R/install/lfric_atm.cloud"
