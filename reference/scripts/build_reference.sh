#!/bin/bash
# Builds the unmodified Fortran simple_diffusion mini-app as the reference.
source "$(dirname "$0")/env.sh"
cd "$R/src/lfric_core/applications/simple_diffusion" || exit 1
make build -j 12 PSYCLONE_TRANSFORMATION=minimum "$@"
