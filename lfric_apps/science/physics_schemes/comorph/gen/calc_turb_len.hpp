// calc_turb_len (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_turb_len(double* zh_eff_p, double* z_theta_p, double* z_rho_p, double* rho_wet_th_p, double* m_v_p, double* rhokm_p, double* bl_w_var_p, double* ls_rain_p, double* ls_snow_p, double* w_p, double* delta_x_p, double* delta_y_p, double* turb_len_p, double* par_radius_amp_um_p);

}  // namespace lfric::physics::cm
