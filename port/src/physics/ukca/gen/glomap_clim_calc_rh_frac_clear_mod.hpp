// glomap_clim_calc_rh_frac_clear_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void glomap_clim_calc_rh_frac_clear(int n_points, double* q_1d_p, double* qcf_1d_p, double* cloud_liq_frac_1d_p, double* cloud_blk_frac_1d_p, double* t_theta_levels_1d_p, double* p_theta_levels_1d_p, double* rhcrit_1d_p, double* rh_clr_1d_p);

}  // namespace lfric::physics::uk
