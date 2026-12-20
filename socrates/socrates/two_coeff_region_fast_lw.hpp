// two_coeff_region_fast_lw (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void two_coeff_region_fast_lw(int& ierr, int n_profile, int n_layer, int n_cloud_top, lg l_ir_source_quad, int n_source_coeff, int n_cloud_type, double* frac_cloud_p, int n_region, int* i_region_cloud_p, double* frac_region_p, double* tau_clr_p, double* tau_p, int isolir, double* trans_p, double* reflect_p, double* source_coeff_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_source_coeff, int nd_cloud_type, int nd_region);

}  // namespace lfric::physics
