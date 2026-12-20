// conv_level_step (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void conv_level_step(int n_points, int max_points, int n_points_res, int n_points_diag, int n_diags_super, int n_fields_tot, lg l_down, lg l_tracer, lg l_last_level, lg l_to_full_level, lg* l_within_bl_p, float* sum_massflux_p, float max_ent_frac, int* index_ij_p, int ij_first, int ij_last, cmpr_type& cmpr, int k, std::string draft_string, float* grid_prev_super_p, float* grid_next_super_p, float* env_prev_super_p, float* env_next_super_p, float* env_k_fields_p, float* layer_mass_step_p, float* frac_level_step_p, float* delta_tv_p, float* par_conv_super_p, float* par_conv_mean_fields_p, float* par_conv_core_fields_p, float* res_source_super_p, float* res_source_fields_p, float* convcloud_super_p, float* fields_2d_p, plume_model_diags_type& plume_model_diags, float* diags_super_p);

}  // namespace lfric::physics::cm
