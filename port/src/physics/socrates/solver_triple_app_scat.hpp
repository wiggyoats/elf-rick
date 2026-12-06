// solver_triple_app_scat (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void solver_triple_app_scat(int n_profile, int n_layer, int n_cloud_top, double* t_p, double* r_p, double* s_down_p, double* s_up_p, double* t_strat_p, double* r_strat_p, double* s_down_strat_p, double* s_up_strat_p, double* t_conv_p, double* r_conv_p, double* s_down_conv_p, double* s_up_conv_p, double* v11_p, double* v12_p, double* v13_p, double* v21_p, double* v22_p, double* v23_p, double* v31_p, double* v32_p, double* v33_p, double* u11_p, double* u12_p, double* u13_p, double* u21_p, double* u22_p, double* u23_p, double* u31_p, double* u32_p, double* u33_p, double* flux_inc_down_p, double* source_ground_free_p, double* source_ground_strat_p, double* source_ground_conv_p, double* albedo_surface_diff_p, double* flux_total_p, int nd_profile, int nd_layer, int id_ct);

}  // namespace lfric::physics
