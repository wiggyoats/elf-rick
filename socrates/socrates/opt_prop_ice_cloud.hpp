// opt_prop_ice_cloud (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void opt_prop_ice_cloud(int& ierr, int n_profile, int n_layer, int n_cloud_top, int* n_cloud_profile_p, int* i_cloud_profile_p, int n_order_phase, lg l_rescale, int n_order_forward, lg l_henyey_greenstein_pf, lg l_solar_phf, lg l_lanczos, int n_order_phase_solar, int n_direction, double* cos_sol_view_p, int i_parametrization_ice, double* ice_cloud_parameter_p, double* ice_mass_frac_p, double* dim_char_ice_p, double* p_p, double* t_p, double* density_p, int n_opt_level_cloud_prsc, double* ice_pressure_prsc_p, double* ice_absorption_prsc_p, double* ice_scattering_prsc_p, double* ice_phase_fnc_prsc_p, double* k_ext_tot_cloud_p, double* k_ext_scat_cloud_p, double* phase_fnc_cloud_p, double* forward_scatter_cloud_p, double* forward_solar_cloud_p, double* phase_fnc_solar_cloud_p, int nd_profile, int nd_radiance_profile, int nd_layer, int id_ct, int nd_direction, int nd_phase_term, int nd_max_order, int nd_cloud_parameter, int nd_profile_prsc, int nd_opt_level_prsc);

}  // namespace lfric::physics
