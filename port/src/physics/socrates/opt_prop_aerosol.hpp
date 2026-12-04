// opt_prop_aerosol (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void opt_prop_aerosol(int& ierr, int n_profile, int first_layer, int last_layer, int n_order_phase, lg l_rescale, int n_order_forward, lg l_henyey_greenstein_pf, int n_aerosol_mr, double* aerosol_mix_ratio_p, int* aerosol_mr_source_p, int* aerosol_mr_type_index_p, int* i_aerosol_parametrization_p, int* i_humidity_pointer_p, double* humidities_p, double delta_humidity, double* mean_rel_humidity_p, double* aerosol_absorption_p, double* aerosol_scattering_p, double* aerosol_phase_fnc_p, lg l_solar_phf, int n_order_phase_solar, int n_direction, double* cos_sol_view_p, double* p_p, double* density_p, int* n_opt_level_aerosol_prsc_p, double* aerosol_pressure_prsc_p, double* aerosol_absorption_prsc_p, double* aerosol_scattering_prsc_p, double* aerosol_phase_fnc_prsc_p, double* k_ext_tot_p, double* k_ext_scat_p, double* phase_fnc_p, double* forward_scatter_p, double* forward_solar_p, double* phase_fnc_solar_p, int nd_profile, int nd_radiance_profile, int nd_layer, int id_lt, int id_lb, int nd_aerosol_species, int nd_aerosol_mixratio, int nd_humidities, int nd_phase_term, int nd_max_order, int nd_direction, int nd_profile_prsc, int nd_opt_level_prsc, int nd_phf_term_prsc);

}  // namespace lfric::physics
