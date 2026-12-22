#!/bin/bash
# Captures of the boundary-layer and surface-albedo kernels for the options that no captured case has, for the kcap tests of
# the device versions (tests/CMakeLists.txt registers them once the captures are there):
#   lam-3dte-seuk               the Smith cloud scheme (bl_imp2: ls_arcld, ls_cld)
#   glob-gal10-dump-ancil-clim  l_albedo_obs (sw_rad_tile: albpft calls 1 and 2, the observed-albedo scaling)
# A few calls of these kernels only; both cases run on one process. Needs install/lfric_atm.capture
# (build_lfric_atm_capture.sh). capture_atm.sh stops if the capture run's checksums differ from the case's.
#   capture_bl_surface.sh [<case> ...]        (default: both)
set -e
here=$(dirname "$0")
[ $# -eq 0 ] && set -- lam-3dte-seuk glob-gal10-dump-ancil-clim
for case in "$@"; do
  case $case in
    # (the first two time steps: bl_imp2 is called twice in each of the two outer iterations of a step)
    lam-3dte-seuk) kernels=bl_exp,bl_exp_du,bl_imp,bl_imp_du,bl_imp2; calls=1,2,3,4,8 ;;
    glob-gal10-dump-ancil-clim) kernels=bl_exp,sw_rad_tile; calls=1,2,3 ;;
    *) echo "capture_bl_surface.sh: no kernel list for $case"; exit 1 ;;
  esac
  KCAP_KERNELS=$kernels KCAP_CALLS=$calls KCAP_MERGE=1 "$here/capture_atm.sh" "$case"
done
