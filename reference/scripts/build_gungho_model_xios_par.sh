#!/bin/bash
# Builds the Fortran gungho_model against XIOS built with parallel NetCDF
# (src/xios-par: system libnetcdf-mpi and libhdf5-openmpi), so it can write
# UGRID output from many processes into one file. The result is copied to
# install/gungho_model.xios-par; rebuild with build_gungho_model.sh to put
# the normal binary back in the source tree.
source "$(dirname "$0")/env.sh"
NC_MPI=/usr/lib/x86_64-linux-gnu/netcdf/mpi
H5_MPI=/usr/lib/x86_64-linux-gnu/hdf5/openmpi
export FFLAGS="$MPI_INC -I$R/src/xios-par/inc -I$R/install/yaxt/include -I/usr/include"
# The MPI NetCDF comes first, so -lnetcdf (and every nc_* call, including
# those from the serial-built netcdf-fortran) resolves to it.
export LDFLAGS="-L$R/src/xios-par/lib -L$NC_MPI -L$H5_MPI -L$R/install/yaxt/lib -Wl,-rpath,$NC_MPI -Wl,-rpath,$H5_MPI"
cd "$R/src/lfric_apps/applications/gungho_model" || exit 1
rm -f bin/gungho_model
make build -j 12 PSYCLONE_TRANSFORMATION=minimum \
     CORE_ROOT_DIR="$R/src/lfric_core" APPS_ROOT_DIR="$R/src/lfric_apps" "$@" || exit 1
cp bin/gungho_model "$R/install/gungho_model.xios-par"
