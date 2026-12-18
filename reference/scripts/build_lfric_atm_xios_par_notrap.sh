#!/bin/bash
# Builds install/lfric_atm.xios-par-notrap: install/lfric_atm.xios-par without the floating-point trap.
# Only for the COSP XIOS output case (UPSTREAM_ISSUES N35): calipso_total_backscatter's level 0 is never
# set, keeps the -finit-real=snan pattern, and XIOS's average stops with SIGFPE under the trap.
# gfortran's -ffpe-trap acts only through the main program (its _gfortran_set_options call at start-up),
# so this recompiles only working/lfric_atm.f90 with the same flags as the fast-debug build minus
# -ffpe-trap=invalid,zero,overflow, into a temporary directory, and links it against the existing
# working/lib/liblfric_atm.a as build_lfric_atm_xios_par.sh does. The source tree is not changed.
# Everything else (-finit-real=snan, -fcheck=all,no-bounds, -Og) is unchanged.
# Needs working/ to hold the objects of the xios-par build (build_lfric_atm_xios_par.sh).
source "$(dirname "$0")/env.sh"
NC_MPI=${NC_MPI:-/usr/lib/x86_64-linux-gnu/netcdf/mpi}
H5_MPI=${H5_MPI:-/usr/lib/x86_64-linux-gnu/hdf5/openmpi}
W="$R/src/lfric_apps/applications/lfric_atm/working"
T=$(mktemp -d "$R/install/notrap.XXXXXX") || exit 1
trap 'rm -rf "${T:?}"' EXIT
cd "$W" || exit 1
$FC -g -Og -ffree-line-length-none -fallow-argument-mismatch -fopenmp \
    -finit-integer=31173 -finit-real=snan -finit-logical=true -finit-character=85 \
    -fcheck=all,no-bounds \
    $MPI_INC -I"$R/src/xios-par/inc" -I"$R/install/yaxt/include" -I"$R/install/shumlib/include" -I/usr/include \
    -Imod -c -o "$T/lfric_atm.o" lfric_atm.f90 || exit 1
$LDMPI -fopenmp -o "$T/lfric_atm" "$T/lfric_atm.o" lib/liblfric_atm.a \
    -L"$R/src/xios-par/lib" -L"$NC_MPI" -L"$H5_MPI" -L"$R/install/yaxt/lib" -L"$R/install/shumlib/lib" \
    -Wl,-rpath,"$NC_MPI" -Wl,-rpath,"$H5_MPI" -Wl,-rpath,"$R/install/shumlib/lib" \
    -lxios -lshum -lyaxt -lyaxt_c -lnetcdff -lnetcdf -lstdc++ || exit 1
cp "$T/lfric_atm" "$R/install/lfric_atm.xios-par-notrap"
