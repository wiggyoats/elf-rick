#!/bin/bash
# Builds lfric_atm with gcov instrumentation in its own working directory
# (working-coverage), to find which source lines a test case executes: the
# porting scope for that case. Result: install/lfric_atm.coverage; run it, then
# gcov over working-coverage (scripts/atm_coverage.py summarises).
source "$(dirname "$0")/env.sh"
export FFLAGS="$FFLAGS -I$R/install/shumlib/include --coverage"
export LDFLAGS="$LDFLAGS -L$R/install/shumlib/lib -Wl,-rpath,$R/install/shumlib/lib --coverage"
cd "$R/src/lfric_apps/applications/lfric_atm" || exit 1
W="$PWD/working-coverage"
make build -j 12 PSYCLONE_TRANSFORMATION=minimum \
     WORKING_DIR="$W" BIN_DIR="$W/bin" \
     CORE_ROOT_DIR="$R/src/lfric_core" APPS_ROOT_DIR="$R/src/lfric_apps" "$@" || exit 1
cp "$W/bin/lfric_atm" "$R/install/lfric_atm.coverage"
