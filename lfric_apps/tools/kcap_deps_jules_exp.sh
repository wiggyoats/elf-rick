#!/bin/bash
A=$(cd "$(dirname "$0")/.." && pwd)   # lfric_apps
X=$(cd "$A/.." && pwd)                 # the directory holding the clones (jules/, ukca/, ...)
JU=${LFRIC_JULES_DIR:-$X/jules}/jules  # translated JULES
UM=$A/science/physics_schemes/um       # translated UM
"$A/tools/kcap_check.sh" jules_exp $JU/phi_m_h.cpp $JU/phi_m_h_vol.cpp $JU/sea_rough_int.cpp $JU/fcdch.cpp $JU/sf_rib.cpp $JU/sf_flux_mod.cpp $JU/sfl_int_mod.cpp $JU/stdev1.cpp $JU/ice_formdrag_lupkes_mod.cpp $JU/calc_air_dens_jls_mod.cpp $JU/jules_gridinit_sf_explicit_jls.cpp $JU/jules_land_sf_explicit_jls.cpp $JU/jules_ssi_sf_explicit_jls.cpp $JU/jules_griddiag_sf_explicit_jls.cpp $JU/surf_couple_explicit_mod.cpp $UM/buoy_tq.cpp $UM/qsat_mod.cpp "$@" $JU/sf_resist_jls.cpp $JU/physiol_jls.cpp $JU/sf_stom.cpp $JU/leaf.cpp $JU/leaf_limits.cpp $JU/smc_ext.cpp $JU/root_frac.cpp $JU/raero.cpp $JU/soil_evap.cpp $JU/leaf_lit.cpp $JU/cancap.cpp $JU/albpft.cpp $JU/microbe.cpp $JU/cn_utils.cpp $JU/tilepts_jls.cpp $JU/sparm_jls.cpp $JU/heat_con_jls_mod.cpp $JU/snowtherm_mod.cpp $JU/elevate.cpp $JU/dewpnt_jls.cpp $JU/set_soil_alb_components.cpp $JU/calc_direct_albsoil_mod.cpp $JU/urbanz0_jls.cpp
