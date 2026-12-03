#!/bin/bash
cd ~/game-opt/lfric-kokkos/port
S=src/physics
tools/kcap_check.sh jules_exp $S/jules/phi_m_h.cpp $S/jules/phi_m_h_vol.cpp $S/jules/sea_rough_int.cpp $S/jules/fcdch.cpp $S/jules/sf_rib.cpp $S/jules/sf_flux_mod.cpp $S/jules/sfl_int_mod.cpp $S/jules/stdev1.cpp $S/jules/ice_formdrag_lupkes_mod.cpp $S/jules/calc_air_dens_jls_mod.cpp $S/jules/jules_gridinit_sf_explicit_jls.cpp $S/jules/jules_land_sf_explicit_jls.cpp $S/jules/jules_ssi_sf_explicit_jls.cpp $S/jules/jules_griddiag_sf_explicit_jls.cpp $S/jules/surf_couple_explicit_mod.cpp $S/um/buoy_tq.cpp $S/um/qsat_mod.cpp "$@"
