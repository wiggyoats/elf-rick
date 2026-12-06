// sf_evap (JULES jules/science/surface/sf_evap_jls.f90): evaporation from the land tiles split into canopy,
// soil, snow and lake components, and the corresponding update of the surface temperature and the grid-box
// fluxes.
//
// Not ported (throw): i_fix_neg_snow /= none, l_irrig_dmd, l_soil_evap_irrig_separate, nsoilt /= 1,
// l_flake_model, and the et_stom diagnostics (sf_diag%l_et_stom*). The irrigation arguments are not passed.
#pragma once

#include "physics/jules/sf_diags_mod.hpp"
#include "physics/um/farray.hpp"

namespace lfric::physics {

void sf_evap(int land_pts, int nsurft, V1<int> land_index, V2<int> surft_index, V1<int> surft_pts, int sm_levels,
             V1<double> fland, V2<double> ashtf_prime_surft, V2<double> canopy, V2<double> dtrdz_1, V2<double> flake,
             V2<double> fracaero_t, V2<double> fracaero_s, V2<double> snow_surft, V2<double> resfs, V2<double> resft,
             V2<double> rhokh_1, V2<double> tile_frac, V1<double> non_irrig_frac, V2<double> smc_soilt,
             V3<double> wt_ext_surft, double timestep, double r_gamma, V2<double> fqw_1, V2<double> fqw_surft,
             V2<double> ftl_1, V2<double> ftl_surft, V2<double> tstar_surft, V2<double> ecan, V2<double> ecan_surft,
             V2<double> elake_surft, V3<double> esoil_soilt, V2<double> esoil_surft, V2<double> ei_surft,
             V3<double> ext_soilt, strnewsfdiag& sf_diag, V1<double> non_lake_frac);

}  // namespace lfric::physics
