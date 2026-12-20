// momentum_eqn (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void momentum_eqn(int n_points, int n_fields_tot, lg l_res_source, lg l_down, int n_points_env, int n_points_next, int n_points_res, int n_points_sublevs, lg* l_within_bl_p, float* layer_mass_step_p, float* sum_massflux_p, float* massflux_d_p, float* par_radius_p, float* q_tot_p, float* delta_t_p, float* nsq_dry_p, float* sublevs_p, int* i_next_p, int j_wex, float* env_k_winds_p, float* par_next_winds_p, float* par_w_drag_p, float* res_source_fields_p);

}  // namespace lfric::physics::cm
