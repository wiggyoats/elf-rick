// solver_mix_direct_hogan (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void solver_mix_direct_hogan(int n_profile, int n_layer, int n_cloud_top, double* t_p, double* r_p, double* s_down_p, double* s_up_p, double* t_cloud_p, double* r_cloud_p, double* s_down_cloud_p, double* s_up_cloud_p, double* v11_p, double* v21_p, double* v12_p, double* v22_p, double* u11_p, double* u12_p, double* u21_p, double* u22_p, double* flux_inc_down_p, double* source_ground_free_p, double* source_ground_cloud_p, double* albedo_surface_diff_p, double* flux_total_p, int nd_profile, int nd_layer, int id_ct);

}  // namespace lfric::physics
