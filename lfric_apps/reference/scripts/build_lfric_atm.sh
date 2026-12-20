#!/bin/bash
# Builds the unmodified Fortran lfric_atm (the full atmosphere model: gungho
# dynamics plus UM physics, JULES, SOCRATES, CASIM and UKCA) as a reference.
# Needs shumlib in install/shumlib (src/shumlib, built with
#   make -f make/vm-x86-gfortran-gcc.mk LIBDIR_OUT=$R/install/shumlib
# serially: its parallel build races on .mod files). The external science
# repositories are cloned over https by build/extract/extract_science.py,
# using the refs in lfric_apps/dependencies.yaml.
source "$(dirname "$0")/env.sh"
export FFLAGS="$FFLAGS -I$R/install/shumlib/include"
export LDFLAGS="$LDFLAGS -L$R/install/shumlib/lib -Wl,-rpath,$R/install/shumlib/lib"
export LD_LIBRARY_PATH=$R/install/shumlib/lib:$LD_LIBRARY_PATH
cd "$R/src/lfric_apps/applications/lfric_atm" || exit 1
make build -j 12 PSYCLONE_TRANSFORMATION=minimum \
     CORE_ROOT_DIR="$R/src/lfric_core" APPS_ROOT_DIR="$R/src/lfric_apps" "$@" || exit 1
cp bin/lfric_atm "$R/install/lfric_atm.fast-debug"
