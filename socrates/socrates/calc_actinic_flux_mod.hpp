// calc_actinic_flux_mod (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"

namespace lfric::physics {

void calc_actinic_flux(strctrl& control, strsphcomp& sph_comp, strsphcommon& sph_common, int n_profile, int n_layer, double* tau_abs_p, double* flux_total_p, double* flux_direct_p, double* sec_0_p, lg l_scale_solar, double* adjust_solar_ke_p, double* actinic_flux_p, int nd_profile, int nd_layer);

}  // namespace lfric::physics
