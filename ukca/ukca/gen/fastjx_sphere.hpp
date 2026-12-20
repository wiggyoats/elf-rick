// fastjx_sphere (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void fastjx_sphere(double gmu, double* rz_p, double* amf2_p, int l1_);

}  // namespace lfric::physics::uk
