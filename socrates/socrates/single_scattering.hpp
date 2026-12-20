// single_scattering (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void single_scattering(int i_scatter_method_band, int n_profile, int i_first_layer, int i_last_layer, double* d_mass_p, double* k_grey_tot_p, double* k_ext_scat_p, double* k_gas_abs_p, double* tau_p, double* omega_p, int nd_profile, int nd_layer, int id_lt, int id_lb);

}  // namespace lfric::physics
