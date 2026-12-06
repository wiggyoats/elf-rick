// mixed_solar_source (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"

namespace lfric::physics {

void mixed_solar_source(strctrl& control, strbound& bound, int n_profile, int n_layer, int n_cloud_top, double* flux_inc_direct_p, lg l_scale_solar, double* adjust_solar_ke_p, double* trans_0_free_dir_p, double* trans_0_free_p, double* source_coeff_free_p, double* g_ff_p, double* g_fc_p, double* g_cf_p, double* g_cc_p, double* trans_0_cloud_dir_p, double* trans_0_cloud_p, double* source_coeff_cloud_p, double* flux_direct_p, double* flux_direct_ground_cloud_p, double* s_up_free_p, double* s_down_free_p, double* s_up_cloud_p, double* s_down_cloud_p, int nd_profile, int nd_layer, int id_ct, int nd_source_coeff);

}  // namespace lfric::physics
