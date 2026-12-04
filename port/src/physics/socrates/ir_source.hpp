// ir_source (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void ir_source(int n_profile, int i_layer_first, int i_layer_last, double* source_coeff_p, double* del_planck_p, lg l_ir_source_quad, double* diff_planck_2_p, double* s_down_p, double* s_up_p, int nd_profile, int nd_layer, int nd_source_coeff);

}  // namespace lfric::physics
