// calc_init_par_fields (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_init_par_fields(int n_points, int nc2, int* index_ic2_p, lg l_down, int i_region, float* pressure_k_p, float* cf_liq_p, float* turb_tl_p, float* turb_qt_p, float* delta_temp_neut_p, float* delta_qvap_neut_p, float* rhpert_t_p, float* fields_par_p, float* pert_tl_p, float* pert_qt_p);

}  // namespace lfric::physics::cm
