// lymana_mod (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void lymana(double* tspo2_p, double* tabj2_p, double* tabjh2o_p, double* tabjch4_p, double* quanta_p, int jo);

}  // namespace lfric::physics::uk
