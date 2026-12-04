// rescale_continuum (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_control.hpp"

namespace lfric::physics {

void rescale_continuum(strctrl& control, int n_profile, int n_layer, int i_continuum, double* p_p, double* t_p, double* density_p, double* water_frac_p, double* amount_continuum_p, int i_fnc, double p_reference, double t_reference, double* scale_parameter_p, int nd_profile, int nd_layer, int nd_scale_variable);

}  // namespace lfric::physics
