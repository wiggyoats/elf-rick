// ukca_wdeprt (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_wdeprt(int p_fieldda, int model_levels, double* drain_p, double* crain_p, double* t_p, double* lat_p, double tstep, double* wetrt_p, double* h_plus_2d_arr_p);

}  // namespace lfric::physics::uk
