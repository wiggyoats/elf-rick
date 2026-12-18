// ukca_radaer_lut_in (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_radaer_get_lut_index_scalar(int nni, double im_m, double ni_min, double ni_max, double ni_c, int& ni_ind, double* ni_c_power_p);
void ukca_radaer_get_lut_index_array(int nni, double* im_m_p, double ni_min, double ni_max, double ni_c, int* ni_ind_p, int length, double* ni_c_power_p);

}  // namespace lfric::physics::uk
