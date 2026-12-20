// ls_cld_c (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void ls_cld_c(double* p_f_p, double* rhcrit_p, double* qsl_f_p, double* qn_f_p, double* q_f_p, double* t_f_p, double* qcl_f_p, double* cf_f_p, double* grid_qc_f_p, double* bs_f_p, int* indx_p, int& points, int& rhc_row_length, int& rhc_rows, int& bl_levels, int& k, lg& l_mixing_ratio);

}  // namespace lfric::physics::hoc
