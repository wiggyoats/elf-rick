// limit_turb_perts (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void limit_turb_perts(double* z_theta_p, double* z_rho_p, double* p_layer_centres_p, double* temperature_p, double* ftl_p, double* fqw_p, double* fu_rh_p, double* fv_rh_p, double* w_var_rh_p);

}  // namespace lfric::physics::cm
