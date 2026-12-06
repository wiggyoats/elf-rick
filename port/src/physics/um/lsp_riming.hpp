// lsp_riming (UM large_scale_precipitation/lsp_riming.f90): riming of ice by cloud liquid.
#pragma once

namespace lfric::physics {

// lsp_riming_mod: lsp_riming
void lsp_riming(int points, float timestep, float* qcl, float* qcf, float* t, const float* area_liq,
                const float* area_mix, const float* cfliq, const float* cficei, const float* rho, float m0,
                const float* tcg, const float* tcgi, const float* corr, const float* ice_nofall, float lfrcp,
                int ice_type, bool l_psd, float* ptransfer, float one_over_tsi, const bool* l_use_agg_vt);

// lsp_riming_mod: lsp_riming_sphere
void lsp_riming_sphere(int points, float timestep, float* qcl, float* qcf, float* t, const float* area_liq,
                       const float* area_mix, const float* cfliq, const float* cficei, const float* rho, float m0,
                       const float* tcg, const float* tcgi, const float* corr, const float* ice_nofall, float lfrcp,
                       int ice_type, bool l_psd, float* ptransfer, float one_over_tsi, const bool* l_use_agg_vt);

// lsp_riming_mod: lsp_riming_graupel
void lsp_riming_graupel(int points, float timestep_mp, float one_over_tsi, const float* qrain, float* qcl,
                        float* qgraup, float* t, const float* cfliq, const float* rho, const float* tcgg,
                        const float* tcggi, const float* corr, float* pgacw, const float* rainfraci,
                        const float* rain_liq, const float* rain_mix, const float* graup_nofall, float* dqprec_liq,
                        float* dqprec_mix, float* precfrac_k);

}  // namespace lfric::physics
