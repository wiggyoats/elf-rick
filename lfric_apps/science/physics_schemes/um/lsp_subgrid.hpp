// lsp_subgrid (UM large_scale_precipitation/lsp_subgrid.f90): sub-grid cloud partitioning.
#pragma once

namespace lfric::physics {

// lsp_subgrid_mod: lsp_subgrid
void lsp_subgrid(int points, float* q, float* qcf_cry, float* qcf_agg, const float* qcftot, float* t,
                 const float* qsl, const float* qs, const float* snow_cry, const float* snow_agg,
                 const float* cry_nofall, const float* agg_nofall, float* q_ice, float* q_clear, float* q_ice_1,
                 float* q_ice_2, float* area_liq, float* area_mix, float* area_ice, float* area_clear,
                 float* area_ice_1, float* area_ice_2, float* areamix_over_cfliq, float* rain_liq, float* rain_mix,
                 float* rain_ice, float* rain_clear, float* cftot, const float* cfliq, float* cfice, float* cficei,
                 float* cf, float* cff, float* rainfrac, float* rainfraci, const float* precfrac_k, float* rain_new,
                 float* dqprec_liq, float* dqprec_mix, float* dqprec_ice, float* dqprec_clear, float* dqprec_new,
                 float lsrcp, const float* rhcpt);

}  // namespace lfric::physics
