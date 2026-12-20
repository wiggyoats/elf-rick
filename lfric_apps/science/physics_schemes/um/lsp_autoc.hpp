// lsp_autoc (UM large_scale_precipitation/lsp_autoc.f90): autoconversion of cloud liquid to rain.
#pragma once

namespace lfric::physics {

// lsp_autoc_mod: lsp_autoc
void lsp_autoc(int points, float timestep, const float* qgraup, float* qcl, float* qrain, const float* t,
               const float* p, const float* cfliq, const float* rhcpt, const float* area_liq,
               const float* area_mix, const float* area_ice, float* rainfrac, float* rain_liq, float* rain_mix,
               float* rain_ice, float* rain_clear, float* rain_new, const float* rho, const float* rhor,
               const float* corr2, float lcrcp, float one_over_tsi, float* ptransfer, float* rftransfer,
               const float* n_drop_tpr, float* n_drop_out, const float* r_theta_levels_c,
               const float* fv_cos_theta_latitude_c, const float* f_arr1, const float* f_arr2,
               const float* f_arr3, float* dqprec_liq, float* dqprec_mix, float* dqprec_new, float* precfrac_k);

}  // namespace lfric::physics
