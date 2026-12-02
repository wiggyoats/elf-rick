#!/bin/bash
# Builds the Fortran gungho_model with a 64-bit solver precision
# (R_SOLVER_PRECISION=64, LFRic's "rsolver64" builds, which the Met Office runs
# some rose-stem tests with, e.g. straka_200m-alt1) in its own working
# directory, so the default 32-bit build is left alone. The result is copied
# to install/gungho_model.fast-debug-rsolver64.
source "$(dirname "$0")/env.sh"
cd "$R/src/lfric_apps/applications/gungho_model" || exit 1
W="$PWD/working-rsolver64"
make build -j 12 PSYCLONE_TRANSFORMATION=minimum R_SOLVER_PRECISION=64 \
     WORKING_DIR="$W" BIN_DIR="$W/bin" \
     CORE_ROOT_DIR="$R/src/lfric_core" APPS_ROOT_DIR="$R/src/lfric_apps" "$@" || exit 1
cp "$W/bin/gungho_model" "$R/install/gungho_model.fast-debug-rsolver64"
