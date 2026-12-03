// lsp_deposition (UM large_scale_precipitation/lsp_deposition.f90): vapour deposition onto ice.
#pragma once

namespace lfric::physics {

// lsp_deposition_mod: lsp_deposition
void lsp_deposition(int points, float timestep, float* q, float* qcl, float* qcf, const float* qcft, float* t,
                    const float* p, const float* q_ice_1, const float* q_ice_2, const float* area_ice_1,
                    const float* area_ice_2, const float* esi, const float* qs, const float* qsl,
                    const float* area_mix, const float* cfliq, const float* cfice, const float* cficei,
                    const float* areamix_over_cfliq, float* cf, float* cfl, float* cff, const float* rho,
                    const float* tcg, const float* tcgi, const float* corr2, const float* rocor,
                    const float* lheat_correc_ice, const float* ice_nofall, float lfrcp, float lsrcp, int ice_type,
                    bool l_psd, float* ptransfer, float* graut_psdep, float one_over_tsi, float* cftransfer,
                    float* cfltransfer, float* cfftransfer, const bool* l_use_agg_vt);

}  // namespace lfric::physics
