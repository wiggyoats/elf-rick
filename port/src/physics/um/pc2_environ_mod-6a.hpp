// pc2_environ_mod-6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void pc2_environ(int npnts, double* qclek_p, double* qclekp1_p, double* qcfek_p, double* qcfekp1_p, double* cflek_p, double* cflekp1_p, double* cffek_p, double* cffekp1_p, double* qclpk_p, double* qcfpk_p, double* dqclek_p, double* dqcfek_p, double* dqclekp1_p, double* dqcfekp1_p, lg l_q_interact, lg* bterm_p, double* dcflek_p, double* dcffek_p, double* dbcfek_p, double* dcflekp1_p, double* dcffekp1_p, double* dbcfekp1_p, int* idx_p, int ni);

}  // namespace lfric::physics
