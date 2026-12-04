// grey_opt_prop (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_out.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

void grey_opt_prop(int& ierr, strctrl& control, strout& radout, int i_band, int n_profile, int n_layer, double* p_p, double* t_p, double* density_p, int n_order_phase, lg l_solar_phf, int n_direction, double* cos_sol_view_p, int i_rayleigh_scheme, int n_gas_rayleigh, int* index_rayleigh_p, double rayleigh_coeff_tot, double* rayleigh_coeff_gas_p, double* gas_mix_ratio_p, lg l_continuum, int n_continuum, double* k_continuum_p, double* amount_continuum_p, int n_aerosol_mr, double* aerosol_mix_ratio_p, int* aerosol_mr_source_p, int* aerosol_mr_type_index_p, int* i_aerosol_parametrization_p, int* i_humidity_pointer_p, double* humidities_p, double delta_humidity, double* mean_rel_humidity_p, double* aerosol_absorption_p, double* aerosol_scattering_p, double* aerosol_phase_fnc_p, int n_ukca_mode, double* ukca_modal_mixr_p, double* ukca_absorption_p, double* ukca_scattering_p, double* ukca_asymmetry_p, int* n_opt_level_aerosol_prsc_p, double* aerosol_pressure_prsc_p, double* aerosol_absorption_prsc_p, double* aerosol_scattering_prsc_p, double* aerosol_phase_fnc_prsc_p, int* n_cloud_profile_p, int* i_cloud_profile_p, int n_cloud_top, int n_condensed, lg* l_cloud_cmp_p, int* i_phase_cmp_p, int* i_condensed_param_p, double* condensed_param_list_p, double* condensed_mix_ratio_p, double* condensed_dim_char_p, double* condensed_rel_var_dens_p, int n_cloud_type, int* i_cloud_type_p, int n_opt_level_drop_prsc, double* drop_pressure_prsc_p, double* drop_absorption_prsc_p, double* drop_scattering_prsc_p, double* drop_phase_fnc_prsc_p, int n_opt_level_ice_prsc, double* ice_pressure_prsc_p, double* ice_absorption_prsc_p, double* ice_scattering_prsc_p, double* ice_phase_fnc_prsc_p, str_ss_prop& ss_prop, double* frac_cloud_p, double* cloud_extinction_p, double* cloud_absorptivity_p, double* ls_cloud_extinction_p, double* ls_cloud_absorptivity_p, double* cnv_cloud_extinction_p, double* cnv_cloud_absorptivity_p, int nd_profile, int nd_radiance_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_continuum, int nd_species, int nd_aerosol_species, int nd_aerosol_mixratio, int nd_humidities, int nd_cloud_parameter, int nd_cloud_component, int nd_cloud_type, int nd_phase_term, int nd_phf_term_aerosol_prsc, int nd_phf_term_cloud_prsc, int nd_max_order, int nd_direction, int nd_ukca_mode, int nd_profile_aerosol_prsc, int nd_profile_cloud_prsc, int nd_opt_level_aerosol_prsc, int nd_opt_level_cloud_prsc);

}  // namespace lfric::physics
