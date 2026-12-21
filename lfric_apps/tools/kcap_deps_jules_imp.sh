#!/bin/bash
A=$(cd "$(dirname "$0")/.." && pwd)   # lfric_apps
X=$(cd "$A/.." && pwd)                 # the directory holding the clones (jules/, ukca/, ...)
JU=${LFRIC_JULES_DIR:-$X/jules}/jules  # translated JULES
UM=$A/science/physics_schemes/um       # translated UM
"$A/tools/kcap_check.sh" jules_imp $JU/im_sf_pt2_jls.cpp $JU/jules_grid_update_implicit_jls.cpp $JU/jules_land_sf_implicit_jls.cpp $JU/sice_htf_jls.cpp $JU/jules_ssi_sf_implicit_jls.cpp $JU/screen_tq_jls.cpp $JU/jules_griddiag_sf_implicit_jls.cpp $JU/surf_couple_implicit_mod.cpp $JU/sf_melt_jls.cpp $JU/sf_evap_jls.cpp $JU/tilepts_jls.cpp $UM/qsat_mod.cpp 2>&1
