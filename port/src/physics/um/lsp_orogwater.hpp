// lsp_orogwater (UM large_scale_precipitation/lsp_orogwater.f90): orographic cloud water (seeder-feeder).
#pragma once

namespace lfric::physics {

// lsp_orogwater_mod: lsp_orogwater
void lsp_orogwater(int points, const float* hmteff, const float* zb, const float* r_theta_levels_c,
                   const float* r_theta_surf_c, const float* fv_cos_theta_latitude_c, const float* p,
                   const float* t, const float* q, const float* qsl, const float* esw, const float* qcl,
                   float* ql_orog, float* cf_orog);

}  // namespace lfric::physics
