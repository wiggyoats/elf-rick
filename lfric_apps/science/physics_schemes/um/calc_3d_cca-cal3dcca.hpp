// calc_3d_cca-cal3dcca (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void calc_3d_cca(int np_field, int npnts, int nlev, int n_cca_lev, int nbl, int* cld_base_p, int* cld_top_p, double* p_lyr_bnds_p, int* frz_lev_p, double* cca_2d_p, double* cca_3d_p, double* z_theta_p, double* z_rho_p);

}  // namespace lfric::physics
