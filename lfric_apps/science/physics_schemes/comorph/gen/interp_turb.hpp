// interp_turb (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void interp_turb(double* z_rho_p, double* z_theta_p, double* bl_w_var_p, double* fb_surf_p, double* zh_p, double* u_s_p, double* taux_p_p, double* tauy_p_p, double* w_var_rh_p, double* fu_rh_p, double* fv_rh_p);

}  // namespace lfric::physics::cm
