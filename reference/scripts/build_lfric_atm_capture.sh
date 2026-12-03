#!/bin/bash
# Builds lfric_atm with kernel-argument capture (reference/kcap) in its own
# working directory, working-capture, copied from the normal build's working
# directory (so build_lfric_atm.sh must have run). The PSy layer is patched by
# kcap/patch_psy.py; the manifest goes to kcap/manifest.json. Result:
# install/lfric_atm.capture. Capture is off unless KCAP_KERNELS is set.
source "$(dirname "$0")/env.sh"
export FFLAGS="$FFLAGS -I$R/install/shumlib/include"
export LDFLAGS="$LDFLAGS -L$R/install/shumlib/lib -Wl,-rpath,$R/install/shumlib/lib"
A="$R/src/lfric_apps/applications/lfric_atm"
W="$A/working-capture"
if [ ! -d "$W" ]; then cp -a "$A/working" "$W" || exit 1; fi
cp "$R/kcap/kcap_mod.f90" "$W/kcap_mod.f90"
python3 "$R/kcap/patch_psy.py" "$W" "$R/kcap/manifest.json" || exit 1
cd "$A" || exit 1
make build -j 12 PSYCLONE_TRANSFORMATION=minimum \
     WORKING_DIR="$W" BIN_DIR="$W/bin" \
     CORE_ROOT_DIR="$R/src/lfric_core" APPS_ROOT_DIR="$R/src/lfric_apps" "$@" || exit 1
cp "$W/bin/lfric_atm" "$R/install/lfric_atm.capture"
