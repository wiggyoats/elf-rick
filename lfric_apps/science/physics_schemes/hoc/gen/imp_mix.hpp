// imp_mix (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void imp_mix(int bl_levels, V2<double> dtrdz_v, double* r_theta_levels_p, double* r_rho_levels_p, array_dims& r_dims, V2<double> gamma_rhokh_rdz_v, V1<double> gamma_rhok_dep_v, V2<double> f_field_v, V1<double> surf_dep_flux_v, V2<double> field_v);

}  // namespace lfric::physics::hoc
