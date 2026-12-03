// lift_par_mod-6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void lift_par_6a(int k, int npnts, int n_wtrac, double* thek_p, double* thekp1_p, double* qek_p, double* qekp1_p, double* qclek_p, double* qcfek_p, double* qclekp1_p, double* qcfekp1_p, double* pkp1_p, double* exkp1_p, double* thpk_p, double* qpk_p, double* qclpk_p, double* qcfpk_p, double* ekp14_p, double* ekp34_p, lg l_q_interact, lg* bwkp1_p, void* wtrac_e_p, void* wtrac_p_p, lg* bgmkp1_p, double* thpkp1_p, double* qpkp1_p, double* qclpkp1_p, double* qcfpkp1_p, double* qlkp1_p, double* qfkp1_p, double* frezkp1_p, int* idx_p, int ni);

}  // namespace lfric::physics
