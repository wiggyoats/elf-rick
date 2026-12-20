// ukca_conserve_mod (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_conserve(int row_length, int rows, int model_levels, int ntracers, double* tracers_p, double* pres_p, double* drain_p, double* crain_p, lg direction);

}  // namespace lfric::physics::uk
