// increment_rad_cf (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void increment_rad_cf(int n_profile, int n_direction, double* azim_factor_p, int n_viewing_level, int* i_rad_layer_p, int i_sph_mode, int i_sph_algorithm, int ms, int ls_trunc, double euler_factor, int isolir, double* mu_0_p, double* kappa_p, double* up_lm_p, int n_red_eigensystem, int n_equation, double* weight_u_p, double* upm_p, double* i_direct_p, double* c_ylm_p, double* flux_direct_p, double* flux_total_p, double* radiance_p, double* j_radiance_p, int nd_profile, int nd_flux_profile, int nd_radiance_profile, int nd_j_profile, int nd_layer, int nd_direction, int nd_viewing_level, int nd_max_order, int nd_sph_equation, int nd_sph_cf_weight, int nd_sph_u_range);

}  // namespace lfric::physics
