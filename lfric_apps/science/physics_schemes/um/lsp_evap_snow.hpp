// lsp_evap_snow (UM large_scale_precipitation/lsp_evap_snow.f90): evaporation of falling snow.
#pragma once

namespace lfric::physics {

// lsp_evap_snow_mod: lsp_evap_snow
void lsp_evap_snow(int points, float timestep, float* q, const float* q_ice, float* qcf, const float* qcft,
                   float* t, const float* p, const float* esw, const float* qsl, const float* area_ice,
                   const float* cficei, float* cf, float* cff, const float* rho, const float* tcg, const float* tcgi,
                   const float* corr2, const float* rocor, const float* ice_nofall, const float* lheat_correc_liq,
                   float lsrcp, int ice_type, bool l_psd, float* ptransfer, float one_over_tsi, float* cftransfer,
                   float* cfftransfer, const bool* l_use_agg_vt);

}  // namespace lfric::physics
