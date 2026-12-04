// trans_source_coeff (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_control.hpp"

namespace lfric::physics {

void trans_source_coeff(strctrl& control, int n_profile, int i_layer_first, int i_layer_last, double* tau_dir_p, double* tau_p, double* sum_p, double* diff_p, double* lambda_p, double* sec_0_p, double* path_div_p, double* gamma_up_p, double* gamma_down_p, double* trans_p, double* reflect_p, double* trans_0_dir_p, double* trans_0_p, double* source_coeff_p, int nd_profile, int id_op_lt, int id_op_lb, int id_trs_lt, int id_trs_lb, int nd_source_coeff);

}  // namespace lfric::physics
