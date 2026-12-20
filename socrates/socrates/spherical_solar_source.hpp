// spherical_solar_source (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"

namespace lfric::physics {

void spherical_solar_source(strbound& bound, strsphcommon& sph_common, strsphcomp& sph_comp, int n_profile, int n_layer, double* trans_0_p, double* source_coeff_p, lg l_scale_solar, double* adjust_solar_ke_p, double* s_down_p, double* s_up_p, int nd_profile, int nd_layer, int nd_source_coeff);

}  // namespace lfric::physics
