// termdd-termdd2a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void termdd(int npnts, int k, lg* bdd_start_p, double* thdd_k_p, double* qdd_k_p, double* the_k_p, double* qe_k_p, double* ppn_mix_dd_p, lg* b_dd_end_p, lg* bdd_on_p);

}  // namespace lfric::physics
