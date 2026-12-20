// ls_cld (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void ls_cld(double* p_theta_levels_p, double* rhcrit_p, int& levels, int& bl_levels, int& rhc_row_length, int& rhc_rows, int* ntml_p, lg* cumulus_p, lg& l_mixing_ratio, double* t_p, double* cf_p, double* q_p, double* qcf_p, double* qcl_p, double* cfl_p, double* cff_p, int& i_err);

}  // namespace lfric::physics::hoc
