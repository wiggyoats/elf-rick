#!/bin/bash
# Builds the f2c debugging copy of lfric_atm: working-dbg, copied from working-capture (so
# build_lfric_atm_capture.sh must have run), with the routines named on the command line instrumented
# with argument dumps (f2c/fdbg.py of the translator given by F2C_DIR, default the UKCA one; the dumps go
# to $F2C_DBG_FILE at run time). Result: install/lfric_atm.dbg, also a capture build (KCAP_*).
#   build_lfric_atm_dbg.sh routine ...     (F2C_DBG_FRESH=1: start again from working-capture)
source "$(dirname "$0")/env.sh"
export FFLAGS="$FFLAGS -I$R/install/shumlib/include"
export LDFLAGS="$LDFLAGS -L$R/install/shumlib/lib -Wl,-rpath,$R/install/shumlib/lib"
A="$R/src/lfric_apps/applications/lfric_atm"
W="$A/working-dbg"
F2C_DIR=${F2C_DIR:-$R/../port/src/physics/ukca/f2c}
[ -n "$F2C_DBG_FRESH" ] && rm -rf "${W:?}"
if [ ! -d "$W" ]; then cp -a "$A/working-capture" "$W" || exit 1; fi
# re-instrument from the pristine sources each time
for f in $(grep -rl 'f2c_dbg_mod, only' --include=*.f90 --include=*.F90 "$W" 2>/dev/null); do
  rel=${f#"$W"/}; cp "$A/working/$rel" "$f"
done
cp "$R/kcap/dbg/f2c_dbg_mod.f90" "$W/ukca/f2c_dbg_mod.f90"
(cd "$F2C_DIR" && python3 fdbg.py "$W" "$@") || exit 1
cd "$A" || exit 1
make build -j 12 PSYCLONE_TRANSFORMATION=minimum \
     WORKING_DIR="$W" BIN_DIR="$W/bin" \
     CORE_ROOT_DIR="$R/src/lfric_core" APPS_ROOT_DIR="$R/src/lfric_apps" || exit 1
cp "$W/bin/lfric_atm" "$R/install/lfric_atm.dbg"
