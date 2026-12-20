// set_det (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void set_det(int n_points, int max_points, int n_points_res, int n_fields_tot, lg l_down, lg l_last_level, lg l_to_full_level, cmpr_type& cmpr, int k, std::string draft_string, float* sublevs_p, int* i_next_p, int& i_next_max, float* core_mean_ratio_p, float* par_mean_w_drag_p, float* par_core_w_drag_p, float* res_source_fields_p, float* par_next_mean_fields_p, float* par_next_core_fields_p, float* par_prev_super_p, float* par_conv_super_p, float* det_mass_d_p, float* det_fields_p);

}  // namespace lfric::physics::cm
