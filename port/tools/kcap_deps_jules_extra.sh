#!/bin/bash
cd ~/game-opt/lfric-kokkos/port
S=src/physics
J=""
for f in snow snowpack canopysnow layersnow compactsnow relayersnow snowgrain tridag hydrol soil_hyd soil_hyd_wt soil_hyd_update soilmc calc_baseflow_jules infiltration_rate calc_zw hyd_con_ch darcy_ch gauss surf_hyd soil_htc ice_htc frunoff sieve; do J="$J $S/jules/${f}_jls.cpp"; done
tools/kcap_check.sh jules_extra $J $S/jules/physiol_jls.cpp $S/jules/sf_stom.cpp $S/jules/leaf.cpp $S/jules/leaf_limits.cpp $S/jules/smc_ext.cpp $S/jules/root_frac.cpp $S/jules/raero.cpp $S/jules/soil_evap.cpp $S/jules/leaf_lit.cpp $S/jules/cancap.cpp $S/jules/albpft.cpp $S/jules/microbe.cpp $S/jules/cn_utils.cpp $S/jules/tilepts_jls.cpp $S/jules/sparm_jls.cpp $S/jules/heat_con_jls_mod.cpp $S/jules/snowtherm_mod.cpp $S/jules/calc_fsat_mod.cpp $S/jules/calc_fit_fsat.cpp $S/jules/set_soil_alb_components.cpp $S/jules/calc_direct_albsoil_mod.cpp $S/jules/elevate.cpp $S/jules/dewpnt_jls.cpp $S/um/qsat_mod.cpp "$@" 2>&1
