// diff_albedo_basis (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void diff_albedo_basis(int n_brdf_basis_fnc, int ls_brdf_trunc, double* f_brdf_p, double* uplm_zero_p, double* diffuse_alb_basis_p, int nd_brdf_basis_fnc, int nd_brdf_trunc, int nd_sph_coeff);

}  // namespace lfric::physics
