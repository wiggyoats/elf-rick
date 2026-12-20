// prsc_opt_prop (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void prsc_opt_prop(int& ierr, int n_profile, int i_first_layer, int i_last_layer, lg l_rescale, int n_order_forward, lg l_henyey_greenstein_pf, int n_order_phase, double* p_p, double* density_p, int n_opt_level_prsc, double* prsc_pressure_p, double* prsc_absorption_p, double* prsc_scattering_p, double* prsc_phase_fnc_p, double* k_ext_tot_p, double* k_ext_scat_p, double* phase_fnc_p, double* forward_scatter_p, double* forward_solar_p, lg l_solar_phf, int n_order_phase_solar, int n_direction, double* mu_v_p, double* phase_fnc_solar_p, int nd_profile, int nd_radiance_profile, int nd_layer, int id_1, int id_2, int nd_direction, int nd_profile_prsc, int nd_opt_level_prsc, int nd_phase_term, int nd_max_order);

}  // namespace lfric::physics
