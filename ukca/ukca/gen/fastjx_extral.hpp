// fastjx_extral (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void fastjx_extral(double* dtaux_p, int l1x, int l2x, int nx, int jtaumx, double atau, double atau0, int* jxtra_p);

}  // namespace lfric::physics::uk
