// comorph_conv_cloud_extras (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void comorph_conv_cloud_extras(int n_conv_levels, double* rho_dry_th_p, double* rho_wet_th_p, double* r_theta_levels_p, double* r_rho_levels_p, double* cca_p, double* ccw_p, double* cca_bulk_p, double* cclwp_p, double* cca_2d_p, double* lcca_p, int* ccb_p, int* cct_p, int* lcbase_p, int* lctop_p, double* cca0_p, double* ccw0_p, double* cclwp0_p, int* ccb0_p, int* cct0_p, int* lcbase0_p);

}  // namespace lfric::physics::cm
