// parcel_dyn (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void parcel_dyn(int n_points, int n_points_prev, int n_points_next, int n_points_env, int n_points_res, int n_points_sublevs, int n_points_diag, int n_diags_super, int n_fields_tot, lg l_down, lg l_tracer, cmpr_type& cmpr, int k, std::string draft_string, int i_call, float* grid_prev_p, float* grid_next_p, lg* l_within_bl_p, float* layer_mass_step_p, float* sum_massflux_p, float* massflux_d_p, float* par_radius_p, float* env_k_fields_p, float* nsq_dry_p, float* par_prev_fields_p, float* par_next_fields_p, float* sublevs_p, int* i_next_p, int* i_sat_p, float* par_w_drag_p, float* prev_ss_p, float* next_ss_p, float* prev_tvl_p, float* next_tvl_p, float* res_source_fields_p, plume_model_diags_type* plume_model_diags_p, float* diags_super_p, int* i_core_sat_p, float* next_core_fields_p, float* core_mean_ratio_p);

}  // namespace lfric::physics::cm
