#!/bin/bash
A=$(cd "$(dirname "$0")/.." && pwd)   # lfric_apps
X=$(cd "$A/.." && pwd)                 # the directory holding the clones (jules/, ukca/, ...)
JU=${LFRIC_JULES_DIR:-$X/jules}/jules  # translated JULES
UM=$A/science/physics_schemes/um       # translated UM
J=""
for f in snow snowpack canopysnow layersnow compactsnow relayersnow snowgrain tridag hydrol soil_hyd soil_hyd_wt soil_hyd_update soilmc calc_baseflow_jules infiltration_rate calc_zw hyd_con_ch darcy_ch gauss surf_hyd soil_htc ice_htc frunoff sieve; do J="$J $JU/${f}_jls.cpp"; done
"$A/tools/kcap_check.sh" jules_extra $J $JU/physiol_jls.cpp $JU/sf_stom.cpp $JU/leaf.cpp $JU/leaf_limits.cpp $JU/smc_ext.cpp $JU/root_frac.cpp $JU/raero.cpp $JU/soil_evap.cpp $JU/leaf_lit.cpp $JU/cancap.cpp $JU/albpft.cpp $JU/microbe.cpp $JU/cn_utils.cpp $JU/tilepts_jls.cpp $JU/sparm_jls.cpp $JU/heat_con_jls_mod.cpp $JU/snowtherm_mod.cpp $JU/calc_fsat_mod.cpp $JU/calc_fit_fsat.cpp $JU/set_soil_alb_components.cpp $JU/calc_direct_albsoil_mod.cpp $JU/elevate.cpp $JU/dewpnt_jls.cpp $UM/qsat_mod.cpp "$@" 2>&1
