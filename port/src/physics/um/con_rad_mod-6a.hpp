// con_rad_mod-6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void con_rad_6a(int k, int npnts, int* start_lev_p, double* ccwk_p, double* ccwkp1_p, double* tmp_ccwkp1_p, double* flxkp1_p, double* delpkp1_p, lg l_q_interact, lg* bterm_p, double* tcw_p, double* cclwp_p, double* lcca_p, int* lcbase_p, int* lctop_p, int* iccb_p, int* icct_p, double* cca_p, int* idx_p, int ni);

}  // namespace lfric::physics
