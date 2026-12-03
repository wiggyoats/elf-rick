// calc_w_eqn (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void calc_w_eqn(int npnts, lg* bterm_p, lg* blowst_p, double* ekp14_p, double* ekp34_p, double* zk_p, double* zkp12_p, double* zkp1_p, double* thek_p, double* thekp1_p, double* thpk_p, double* thpkp1_p, double* qek_p, double* qekp1_p, double* qpk_p, double* qpkp1_p, double* qclek_p, double* qclekp1_p, double* qclpk_p, double* qclpkp1_p, double* qcfek_p, double* qcfekp1_p, double* qcfpk_p, double* qcfpkp1_p, double* w2p_k_p, double* w2p_kp1_p, int* idx_p, int ni);

}  // namespace lfric::physics
