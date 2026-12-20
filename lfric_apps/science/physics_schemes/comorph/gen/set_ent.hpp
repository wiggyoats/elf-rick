// set_ent (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void set_ent(int n_points, int n_fields_tot, int max_points, int n_points_diag, int n_diags_super, lg l_to_full_level, float max_ent_frac, float* par_conv_mean_fields_p, float* env_k_fields_p, float* grid_prev_super_p, float* grid_next_super_p, float* par_conv_super_p, lg* l_within_bl_p, float* core_mean_ratio_p, float* layer_mass_step_p, float* sum_massflux_p, float* ent_fields_p, float* ent_mass_d_p, float* core_ent_ratio_p, plume_model_diags_type& plume_model_diags, float* diags_super_p);

}  // namespace lfric::physics::cm
