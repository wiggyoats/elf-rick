// solar_coefficient_basic (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_control.hpp"

namespace lfric::physics {

void solar_coefficient_basic(strctrl& control, int n_profile, int i_layer_first, int i_layer_last, double* omega_p, double* asymmetry_p, double* sec_0_p, double* path_div_p, double* sum_p, double* diff_p, double* lambda_p, double* gamma_up_p, double* gamma_down_p, int nd_profile, int id_lt, int id_lb, int id_trs_lt, int id_trs_lb);

}  // namespace lfric::physics
