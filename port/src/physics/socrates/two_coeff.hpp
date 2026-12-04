// two_coeff (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_control.hpp"

namespace lfric::physics {

void two_coeff(int& ierr, strctrl& control, int n_profile, int i_layer_first, int i_layer_last, int i_2stream, double* asymmetry_p, double* omega_p, double* tau_dir_p, double* tau_p, int isolir, double* sec_0_p, double* path_div_p, double* trans_p, double* reflect_p, double* trans_0_dir_p, double* trans_0_p, double* source_coeff_p, int nd_profile, int id_op_lt, int id_op_lb, int id_trs_lt, int id_trs_lb, int nd_source_coeff);

}  // namespace lfric::physics
