// fastjx_opmie (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void fastjx_opmie(double* dtaux_p, double* pomegax_p, double u0, double* rfl_p, double* amf2_p, int* jxtra_p, double* fjact_p, double* fjtop_p, double* fjbot_p, double* fsbot_p, double* fjflx_p, double* flxd_p, double* flxd0_p);

}  // namespace lfric::physics::uk
