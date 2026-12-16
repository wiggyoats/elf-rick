#!/bin/bash
# Builds the unmodified Fortran lfric_atm against the XIOS built with parallel NetCDF (src/xios-par:
# system libnetcdf-mpi and libhdf5-openmpi). The usual reference, install/lfric_atm.fast-debug, is linked
# against the serial-NetCDF src/xios. That XIOS switches to per-rank "multiple_file" mode when
# several ranks read a file, so start dumps and IAU increments cannot be read on more than one rank. It
# also refuses UGRID diagnostic output even on one rank: "[ type = multiple_file ] is not yet
# implemented for UGRID files".
# Same flags as build_lfric_atm.sh, with xios-par and the MPI NetCDF/HDF5 put first, as in
# build_gungho_model_xios_par.sh.
# Result: install/lfric_atm.xios-par. The source tree's bin/lfric_atm is saved before the build and
# put back afterwards, so this script does not replace the normal binary.
source "$(dirname "$0")/env.sh"
NC_MPI=${NC_MPI:-/usr/lib/x86_64-linux-gnu/netcdf/mpi}
H5_MPI=${H5_MPI:-/usr/lib/x86_64-linux-gnu/hdf5/openmpi}
export FFLAGS="$MPI_INC -I$R/src/xios-par/inc -I$R/install/yaxt/include -I$R/install/shumlib/include -I/usr/include"
# The MPI NetCDF comes first, so -lnetcdf (and every nc_* call, including those from the serial-built
# netcdf-fortran) resolves to it.
export LDFLAGS="-L$R/src/xios-par/lib -L$NC_MPI -L$H5_MPI -L$R/install/yaxt/lib -L$R/install/shumlib/lib \
 -Wl,-rpath,$NC_MPI -Wl,-rpath,$H5_MPI -Wl,-rpath,$R/install/shumlib/lib"
export LD_LIBRARY_PATH=$R/install/shumlib/lib:$LD_LIBRARY_PATH
cd "$R/src/lfric_apps/applications/lfric_atm" || exit 1
SAVED=""
if [ -f bin/lfric_atm ]; then
  SAVED=$(mktemp "$R/install/lfric_atm.bin-saved.XXXXXX") || exit 1
  cp -p bin/lfric_atm "$SAVED" || exit 1
fi
rm -f bin/lfric_atm
make build -j "${JOBS:-8}" PSYCLONE_TRANSFORMATION=minimum \
     CORE_ROOT_DIR="$R/src/lfric_core" APPS_ROOT_DIR="$R/src/lfric_apps" "$@"
STATUS=$?
[ $STATUS -eq 0 ] && cp bin/lfric_atm "$R/install/lfric_atm.xios-par"
if [ -n "$SAVED" ]; then mv -f "$SAVED" bin/lfric_atm; fi
exit $STATUS
