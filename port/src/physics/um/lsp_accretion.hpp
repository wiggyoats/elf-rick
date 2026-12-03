// lsp_accretion (UM large_scale_precipitation/lsp_accretion.f90): accretion of cloud liquid by rain.
#pragma once

namespace lfric::physics {

// lsp_accretion_mod: lsp_accretion
void lsp_accretion(int points, float timestep, const float* qgraup, float* qcl, float* qrain, const float* cfliq,
                   const float* rainfrac, const float* rain_liq, const float* rain_mix, const float* rho,
                   const float* corr, const float* dhir, const float* rain_nofall, float* ptransfer,
                   float one_over_tsi, const float* r_theta_levels_c, const float* fv_cos_theta_latitude_c,
                   const float* f_arr1, const float* f_arr2, const float* f_arr3, bool l_update_dqprec,
                   float* dqprec_liq, float* dqprec_mix, float* precfrac_k);

}  // namespace lfric::physics
