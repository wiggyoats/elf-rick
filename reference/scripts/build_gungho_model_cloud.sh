#!/bin/bash
# Builds the unmodified Fortran gungho_model on a stock Ubuntu 24.04 machine (gfortran 13, OpenMPI 4,
# system MPI NetCDF/HDF5) against the parallel-NetCDF XIOS in src/xios-par.  Like build_gungho_model_xios_par.sh
# but with portable paths.  Needs install/yaxt and venv (psyclone==3.3.1, rose_picker, pyyaml, jinja2).
# Result: install/gungho_model.cloud.   Override: JOBS (default 2), NC_MPI, H5_MPI.
source "$(dirname "$0")/env.sh"
JOBS=${JOBS:-2}
NC_MPI=${NC_MPI:-/usr/lib/x86_64-linux-gnu/netcdf/mpi}
H5_MPI=${H5_MPI:-/usr/lib/x86_64-linux-gnu/hdf5/openmpi}
export FFLAGS="$MPI_INC -I$R/src/xios-par/inc -I$R/install/yaxt/include -I/usr/include"
export LDFLAGS="-L$R/src/xios-par/lib -L$NC_MPI -L$H5_MPI -L$R/install/yaxt/lib \
 -Wl,-rpath,$NC_MPI -Wl,-rpath,$H5_MPI -Wl,-rpath,$R/install/yaxt/lib"
cd "$R/src/lfric_apps/applications/gungho_model" || exit 1
rm -f bin/gungho_model
make build -j "$JOBS" PSYCLONE_TRANSFORMATION=minimum \
     CORE_ROOT_DIR="$R/src/lfric_core" APPS_ROOT_DIR="$R/src/lfric_apps" "$@" || exit 1
mkdir -p "$R/install"
cp bin/gungho_model "$R/install/gungho_model.cloud"
