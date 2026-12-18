// glomap_clim_calc_aird_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void glomap_clim_calc_aird(int n_points, double* p_theta_levels_1d_p, double* t_theta_levels_1d_p, double* aird_p);

}  // namespace lfric::physics::uk
