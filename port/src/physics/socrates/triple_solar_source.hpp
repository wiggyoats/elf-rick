// triple_solar_source (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"

namespace lfric::physics {

void triple_solar_source(strctrl& control, strbound& bound, int n_profile, int n_layer, int n_cloud_top, int n_region, double* flux_inc_direct_p, lg l_scale_solar, double* adjust_solar_ke_p, double* trans_0_dir_p, double* trans_0_p, double* source_coeff_p, double* v11_p, double* v12_p, double* v13_p, double* v21_p, double* v22_p, double* v23_p, double* v31_p, double* v32_p, double* v33_p, double* flux_direct_p, double* flux_direct_ground_p, double* s_up_p, double* s_down_p, int nd_profile, int nd_layer, int id_ct, int nd_source_coeff, int nd_region);

}  // namespace lfric::physics
