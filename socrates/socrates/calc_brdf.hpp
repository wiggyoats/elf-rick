// calc_brdf (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void calc_brdf(int isolir, int ms_min, int ms_max, int* ia_sph_mm_p, double* uplm_sol_p, double* uplm_zero_p, int n_brdf_basis_fnc, int ls_brdf_trunc, double* f_brdf_p, int n_profile, int n_direction, double* direction_p, double* brdf_sol_p, double* brdf_hemi_p, int nd_profile, int nd_radiance_profile, int nd_direction, int nd_max_order, int nd_sph_coeff, int nd_brdf_basis_fnc, int nd_brdf_trunc);

}  // namespace lfric::physics
