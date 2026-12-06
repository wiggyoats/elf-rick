// opt_prop_ukca_aerosol (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void opt_prop_ukca_aerosol(int n_profile, int first_layer, int last_layer, int n_order_phase, lg l_rescale, int n_order_forward, int n_ukca_mode, double* ukca_modal_mixr_p, double* ukca_absorption_p, double* ukca_scattering_p, double* ukca_asymmetry_p, double* k_ext_tot_p, double* k_ext_scat_p, double* phase_fnc_p, double* forward_scatter_p, int nd_profile, int nd_layer, int id_lt, int id_lb, int nd_ukca_mode, int nd_max_order);

}  // namespace lfric::physics
