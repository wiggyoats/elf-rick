// fastjx_sphere (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void fastjx_sphere(double gmu, double* rz_p, double* amf2_p, int l1_);

}  // namespace lfric::physics::uk
