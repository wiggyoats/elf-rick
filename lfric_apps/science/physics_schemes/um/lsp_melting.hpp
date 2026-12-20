// lsp_melting (UM large_scale_precipitation/lsp_melting.f90): melting of falling ice.
#pragma once

namespace lfric::physics {

// lsp_melting_mod: lsp_melting
void lsp_melting(int points, float timestep, const float* q, const float* q_ice, const float* qgraup, float* qcf,
                 const float* qcft, float* qrain, const float* qsl, float* t, const float* p, const float* area_liq,
                 const float* area_mix, const float* area_ice, const float* area_clear, const float* cficei,
                 const float* frac_ice_above, float* rainfrac, float* rain_liq, float* rain_mix, float* rain_ice,
                 float* rain_clear, float* rain_new, float* cf, float* cff, const float* rho, const float* rhor,
                 float m0, const float* tcg, const float* tcgi, const float* corr2, const float* rocor,
                 const float* ice_nofall, float lfrcp, int ice_type, bool l_psd, float* ptransfer,
                 float one_over_tsi, float* cftransfer, float* cfftransfer, float* rftransfer,
                 const bool* l_use_agg_vt, float* dqprec_ice, float* dqprec_mix, float* dqprec_new,
                 float* precfrac_k);

}  // namespace lfric::physics
