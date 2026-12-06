// prsc_gather_spline (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void prsc_gather_spline(int& ierr, int n_profile, int i_first_layer, int i_last_layer, double* p_eval_p, int n_opt_level_prsc, double* prsc_pressure_p, double* prsc_opt_property_p, double* opt_property_p, int nd_profile, int nd_layer, int id_1, int id_2, int nd_profile_prsc, int nd_opt_level_prsc);

}  // namespace lfric::physics
