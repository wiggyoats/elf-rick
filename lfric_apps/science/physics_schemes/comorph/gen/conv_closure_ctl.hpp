// conv_closure_ctl (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void conv_closure_ctl(int n_updraft_layers, int n_dndraft_layers, int ij_first, int ij_last, int n_fields_tot, cmpr_type* cmpr_any_p, double* layer_mass_p, fields_type& fields_np1, V3<parcel_type> updraft_fallback_par_gen_v, V3<parcel_type> dndraft_fallback_par_gen_v, V3<res_source_type> updraft_res_source_v, V3<res_source_type> updraft_fallback_res_source_v, V3<res_source_type> dndraft_res_source_v, V3<res_source_type> dndraft_fallback_res_source_v, float* updraft_fields_2d_p, float* dndraft_fields_2d_p, comorph_diags_type& comorph_diags, draft_diags_super_type& updraft_diags_super, draft_diags_super_type& updraft_fallback_diags_super, draft_diags_super_type& dndraft_diags_super, draft_diags_super_type& dndraft_fallback_diags_super);

}  // namespace lfric::physics::cm
