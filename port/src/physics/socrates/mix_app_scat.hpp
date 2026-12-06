// mix_app_scat (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void mix_app_scat(int n_profile, int n_layer, int n_cloud_top, double* t_free_p, double* r_free_p, double* s_down_free_p, double* s_up_free_p, double* t_cloud_p, double* r_cloud_p, double* s_down_cloud_p, double* s_up_cloud_p, double* g_ff_p, double* g_fc_p, double* g_cf_p, double* g_cc_p, double* b_ff_p, double* b_fc_p, double* b_cf_p, double* b_cc_p, double* flux_inc_down_p, double* source_ground_p, double* albedo_surface_diff_p, double* flux_diffuse_p, int nd_profile, int nd_layer, int id_ct);

}  // namespace lfric::physics
