// cloud_w_mod-6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void cloud_w_6a(int k, int npnts, int* start_lev_p, double* flxkp1_p, double* qclpk_p, double* qcfpk_p, double* qsekp1_p, double* delpkp1_p, lg* bwkp1_p, lg* bland_p, lg* bterm_p, lg l_q_interact, int* lcbase_p, int* lctop_p, double* qclpkp1_p, double* qcfpkp1_p, double* tcw_p, double* depth_p, double* cclwp_p, double* lcca_p, int* iccb_p, int* icct_p, double* prekp1_p, double* cca_p, double* ccwkp1_p, int* idx_p, int ni);

}  // namespace lfric::physics
