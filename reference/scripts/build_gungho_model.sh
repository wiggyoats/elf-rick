#!/bin/bash
# Builds the unmodified Fortran gungho_model app from lfric_apps as a reference.
source "$(dirname "$0")/env.sh"
cd "$R/src/lfric_apps/applications/gungho_model" || exit 1
make build -j 12 PSYCLONE_TRANSFORMATION=minimum \
     CORE_ROOT_DIR="$R/src/lfric_core" APPS_ROOT_DIR="$R/src/lfric_apps" "$@"
