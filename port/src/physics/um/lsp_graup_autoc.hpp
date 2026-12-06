// lsp_graup_autoc (UM large_scale_precipitation/lsp_graup_autoc.f90): autoconversion of snow to graupel.
#pragma once

namespace lfric::physics {

// lsp_graup_autoc_mod: lsp_graup_autoc
void lsp_graup_autoc(int points, float timestep, const float* qrain, float* qcf_agg, float* qgraup, const float* t,
                     const float* rho, const float* psacw, const float* psdep, float* ptransfer,
                     const float* agg_nofall, float one_over_tsi, const float* area_mix, const float* area_mix_orog,
                     const bool* l_enh_rime, float* dqprec_mix, float* dqprec_ice, float* dqprec_new,
                     const float* rain_mix, const float* rain_ice, float* rain_new, float* precfrac_k);

}  // namespace lfric::physics
