// scale_absorb (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void scale_absorb(int& ierr, int n_profile, int n_layer, double* p_p, double* t_p, double* gas_frac_rescaled_p, int i_fnc, double p_reference, double t_reference, double* scale_parameter_p, int iex, int i_band, lg l_doppler, double doppler_correction, int nd_profile, int nd_layer, int nd_scale_variable);

}  // namespace lfric::physics
