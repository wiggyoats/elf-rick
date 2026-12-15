// ukca_um_strat_photol_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void strat_photol(int row_length, int rows, V2<std::string>& spj, double* pressure_p, double* temp_p, double* ozonecol_p, double* cos_zenith_angle_p, int* current_time_p, V3<double> photrates_v);

}  // namespace lfric::physics::uk
