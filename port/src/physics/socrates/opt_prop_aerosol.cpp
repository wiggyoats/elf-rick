// opt_prop_aerosol (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/opt_prop_aerosol.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"

namespace lfric::physics {

// opt_prop_aerosol (opt_prop_aerosol.f90 lines 33-811)
void opt_prop_aerosol(int& ierr, int n_profile, int first_layer, int last_layer, int n_order_phase, lg l_rescale, int n_order_forward, lg l_henyey_greenstein_pf, int n_aerosol_mr, double* aerosol_mix_ratio_p, int* aerosol_mr_source_p, int* aerosol_mr_type_index_p, int* i_aerosol_parametrization_p, int* i_humidity_pointer_p, double* humidities_p, double delta_humidity, double* mean_rel_humidity_p, double* aerosol_absorption_p, double* aerosol_scattering_p, double* aerosol_phase_fnc_p, lg l_solar_phf, int n_order_phase_solar, int n_direction, double* cos_sol_view_p, double* p_p, double* density_p, int* n_opt_level_aerosol_prsc_p, double* aerosol_pressure_prsc_p, double* aerosol_absorption_prsc_p, double* aerosol_scattering_prsc_p, double* aerosol_phase_fnc_prsc_p, double* k_ext_tot_p, double* k_ext_scat_p, double* phase_fnc_p, double* forward_scatter_p, double* forward_solar_p, double* phase_fnc_solar_p, int nd_profile, int nd_radiance_profile, int nd_layer, int id_lt, int id_lb, int nd_aerosol_species, int nd_aerosol_mixratio, int nd_humidities, int nd_phase_term, int nd_max_order, int nd_direction, int nd_profile_prsc, int nd_opt_level_prsc, int nd_phf_term_prsc) {
  using rad_pcf::ip_aersrc_arcl_ron;
  using rad_pcf::ip_aersrc_classic_ron;
  using rad_pcf::ip_aersrc_cusack_ron;
  using errormessagelength_mod::errormessagelength;
  Fa<double, 3> aerosol_mix_ratio(aerosol_mix_ratio_p, 1, nd_profile, 1, nd_layer, 1, nd_aerosol_mixratio);
  Fa<int, 1> aerosol_mr_source(aerosol_mr_source_p, 1, nd_aerosol_mixratio);
  Fa<int, 1> aerosol_mr_type_index(aerosol_mr_type_index_p, 1, nd_aerosol_mixratio);
  Fa<int, 1> i_aerosol_parametrization(i_aerosol_parametrization_p, 1, nd_aerosol_species);
  Fa<int, 2> i_humidity_pointer(i_humidity_pointer_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> humidities(humidities_p, 1, nd_humidities, 1, nd_aerosol_species);
  Fa<double, 2> mean_rel_humidity(mean_rel_humidity_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> aerosol_absorption(aerosol_absorption_p, 1, nd_humidities, 1, nd_aerosol_species);
  Fa<double, 2> aerosol_scattering(aerosol_scattering_p, 1, nd_humidities, 1, nd_aerosol_species);
  Fa<double, 3> aerosol_phase_fnc(aerosol_phase_fnc_p, 1, nd_humidities, 1, nd_phase_term, 1, nd_aerosol_species);
  Fa<double, 2> cos_sol_view(cos_sol_view_p, 1, nd_radiance_profile, 1, nd_direction);
  Fa<double, 2> p(p_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> density(density_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 1> n_opt_level_aerosol_prsc(n_opt_level_aerosol_prsc_p, 1, nd_aerosol_species);
  Fa<double, 3> aerosol_pressure_prsc(aerosol_pressure_prsc_p, 1, nd_profile_prsc, 1, nd_opt_level_prsc, 1, nd_aerosol_species);
  Fa<double, 3> aerosol_absorption_prsc(aerosol_absorption_prsc_p, 1, nd_profile_prsc, 1, nd_opt_level_prsc, 1, nd_aerosol_species);
  Fa<double, 3> aerosol_scattering_prsc(aerosol_scattering_prsc_p, 1, nd_profile_prsc, 1, nd_opt_level_prsc, 1, nd_aerosol_species);
  Fa<double, 4> aerosol_phase_fnc_prsc(aerosol_phase_fnc_prsc_p, 1, nd_profile_prsc, 1, nd_opt_level_prsc, 1, nd_phf_term_prsc, 1, nd_aerosol_species);
  Fa<double, 2> k_ext_tot(k_ext_tot_p, 1, nd_profile, id_lt, id_lb);
  Fa<double, 2> k_ext_scat(k_ext_scat_p, 1, nd_profile, id_lt, id_lb);
  Fa<double, 3> phase_fnc(phase_fnc_p, 1, nd_profile, id_lt, id_lb, 1, nd_max_order);
  Fa<double, 2> forward_scatter(forward_scatter_p, 1, nd_profile, id_lt, id_lb);
  Fa<double, 2> forward_solar(forward_solar_p, 1, nd_profile, id_lt, id_lb);
  Fa<double, 3> phase_fnc_solar(phase_fnc_solar_p, 1, nd_radiance_profile, id_lt, id_lb, 1, nd_direction);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "OPT_PROP_AEROSOL";
  [[maybe_unused]] lg l_use_hg_phf = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_interpolate_hum = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int j_mr = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int id = uninit_value<int>();
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] int i_pointer = uninit_value<int>();
  [[maybe_unused]] Fal<double, 1> k_scatter; k_scatter.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> asymmetry; asymmetry.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> ks_phf; ks_phf.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> phf_coeff; phf_coeff.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> weight_upper; weight_upper.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 2> k_ext_scat_comp; k_ext_scat_comp.allocate(1, nd_profile, id_lt, id_lb);
  [[maybe_unused]] Fal<double, 2> k_ext_tot_comp; k_ext_tot_comp.allocate(1, nd_profile, id_lt, id_lb);
  [[maybe_unused]] Fal<double, 3> phase_fnc_comp; phase_fnc_comp.allocate(1, nd_profile, id_lt, id_lb, 1, nd_max_order);
  [[maybe_unused]] Fal<double, 3> phase_fnc_solar_comp; phase_fnc_solar_comp.allocate(1, nd_radiance_profile, id_lt, id_lb, 1, nd_direction);
  [[maybe_unused]] Fal<double, 2> forward_scatter_comp; forward_scatter_comp.allocate(1, nd_profile, id_lt, id_lb);
  [[maybe_unused]] Fal<double, 2> forward_solar_comp; forward_solar_comp.allocate(1, nd_profile, id_lt, id_lb);
  [[maybe_unused]] double cnst1 = uninit_value<double>();
  [[maybe_unused]] Fal<double, 1> p_legendre_ls; p_legendre_ls.allocate(1, nd_radiance_profile);
  [[maybe_unused]] Fal<double, 1> p_legendre_ls_m1; p_legendre_ls_m1.allocate(1, nd_radiance_profile);
  [[maybe_unused]] Fal<double, 1> p_legendre_tmp; p_legendre_tmp.allocate(1, nd_radiance_profile);
  [[maybe_unused]] Fal<double, 1> phase_fnc_solar_tmp; phase_fnc_solar_tmp.allocate(1, nd_radiance_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  { const int _e1 = n_aerosol_mr;
  for (j_mr = 1; j_mr <= _e1; ++j_mr) {
    if ((((aerosol_mr_source(j_mr) == ip_aersrc_cusack_ron) || (aerosol_mr_source(j_mr) == ip_aersrc_classic_ron)) || (aerosol_mr_source(j_mr) == ip_aersrc_arcl_ron))) {
      throw std::runtime_error("opt_prop_aerosol: lines 292-802 not ported (not run in the reference cases)");
    }
  } }
}

}  // namespace lfric::physics
