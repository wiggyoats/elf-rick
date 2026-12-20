// lsp_fall (UM large_scale_precipitation/lsp_fall.f90): sedimentation of ice, rain and graupel.
#pragma once

namespace lfric::physics {

// lsp_fall_mod: lsp_fall
void lsp_fall(int points, float* qcf_cry_0, float* qcf_agg_0, const float* frac_agg, float* qrain_0, float* qgraup_0,
              const float* t, const float* snow_agg, const float* snow_cry, const float* rainrate,
              const float* grauprate, float* snowt_agg, float* snowt_cry, float* rainratet, float* graupratet,
              float* vf_agg, float* vf_cry, float* vf_rain, float* vf_graup, const float* area_clear,
              const float* area_ice, const float* cfice, const float* cficei, const float* frac_ice_above,
              float* frac_ice_fall, float* cf, float* cfl, float* cff, const float* rho, const float* rhor,
              const float* tcgi, const float* tcgci, const float* corr, const float* dhi, const float* dhir,
              const float* rainfrac, float* d_qcf_cry_dt, float* d_qcf_agg_dt, float* d_qrain_dt,
              float* d_qgraup_dt, float one_over_tsi, float* cftransfer, float* cfftransfer, const float* uk,
              const float* vk, const float* ukp1, const float* vkp1, const float* r_theta_levels_c,
              const float* fv_cos_theta_latitude_c, const bool* l_use_agg_vt, float* vm_used);

// lsp_fall_mod: lsp_fall_rain
void lsp_fall_rain(int points, float* qrain_0, const float* rho, const float* rhor, const float* corr,
                   const float* dhi, const float* dhir, const float* rainrate, float* rainratet, float* vf_rain,
                   float one_over_tsi, const float* rainfrac, float* d_qrain_dt);

// lsp_fall_mod: lsp_fall_graupel
void lsp_fall_graupel(int points, float* qgraup_0, const float* rho, const float* rhor, const float* corr,
                      const float* dhi, const float* dhir, const float* grauprate, float* graupratet, float* vf_graup,
                      float one_over_tsi, const float* rainfrac, float* d_qgraup_dt);

}  // namespace lfric::physics
