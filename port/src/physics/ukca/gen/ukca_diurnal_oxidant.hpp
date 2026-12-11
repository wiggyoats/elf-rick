// ukca_diurnal_oxidant (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_int_cosz(int row_length, int rows, double* sin_latitude_p, double* cos_latitude_p, double* tan_latitude_p, double sindec, double* cos_zenith_angle_p, double* int_zenith_angle_p);
void dealloc_diurnal_oxidant();
void ukca_set_diurnal_ox_col(std::string species, double* field_p, int n_points, int ix, int jy);

}  // namespace lfric::physics::uk
