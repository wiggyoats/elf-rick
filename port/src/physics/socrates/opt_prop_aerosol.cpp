// opt_prop_aerosol (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/opt_prop_aerosol.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/prsc_opt_prop.hpp"

namespace lfric::physics {

// opt_prop_aerosol (opt_prop_aerosol.f90 lines 33-811)
void opt_prop_aerosol(int& ierr, int n_profile, int first_layer, int last_layer, int n_order_phase, lg l_rescale, int n_order_forward, lg l_henyey_greenstein_pf, int n_aerosol_mr, double* aerosol_mix_ratio_p, int* aerosol_mr_source_p, int* aerosol_mr_type_index_p, int* i_aerosol_parametrization_p, int* i_humidity_pointer_p, double* humidities_p, double delta_humidity, double* mean_rel_humidity_p, double* aerosol_absorption_p, double* aerosol_scattering_p, double* aerosol_phase_fnc_p, lg l_solar_phf, int n_order_phase_solar, int n_direction, double* cos_sol_view_p, double* p_p, double* density_p, int* n_opt_level_aerosol_prsc_p, double* aerosol_pressure_prsc_p, double* aerosol_absorption_prsc_p, double* aerosol_scattering_prsc_p, double* aerosol_phase_fnc_prsc_p, double* k_ext_tot_p, double* k_ext_scat_p, double* phase_fnc_p, double* forward_scatter_p, double* forward_solar_p, double* phase_fnc_solar_p, int nd_profile, int nd_radiance_profile, int nd_layer, int id_lt, int id_lb, int nd_aerosol_species, int nd_aerosol_mixratio, int nd_humidities, int nd_phase_term, int nd_max_order, int nd_direction, int nd_profile_prsc, int nd_opt_level_prsc, int nd_phf_term_prsc) {
  using rad_pcf::i_err_fatal;
  using rad_pcf::ip_aerosol_param_dry;
  using rad_pcf::ip_aerosol_param_moist;
  using rad_pcf::ip_aerosol_param_phf_dry;
  using rad_pcf::ip_aerosol_param_phf_moist;
  using rad_pcf::ip_aerosol_unparametrized;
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
      j = aerosol_mr_type_index(j_mr);
      if ((((((n_order_phase == 1)) && ((i_aerosol_parametrization(j) == ip_aerosol_param_dry))) && l_rescale) && ((n_order_forward == 2)))) {
        { const int _e2 = last_layer;
        for (i = first_layer; i <= _e2; ++i) {
          { const int _e3 = n_profile;
          for (l = 1; l <= _e3; ++l) {
            k_ext_tot(l, i) = (k_ext_tot(l, i) + (aerosol_mix_ratio(l, i, j_mr) * aerosol_absorption(1, j)));
            k_scatter(l) = (aerosol_mix_ratio(l, i, j_mr) * aerosol_scattering(1, j));
            k_ext_scat(l, i) = (k_ext_scat(l, i) + k_scatter(l));
            ks_phf(l) = (k_scatter(l) * aerosol_phase_fnc(1, 1, j));
            phase_fnc(l, i, 1) = (phase_fnc(l, i, 1) + ks_phf(l));
            forward_scatter(l, i) = (forward_scatter(l, i) + (ks_phf(l) * aerosol_phase_fnc(1, 1, j)));
          } }
        } }
      } else if (((((n_order_phase == 1)) && ((i_aerosol_parametrization(j) == ip_aerosol_param_dry))) && (!l_rescale))) {
        { const int _e4 = last_layer;
        for (i = first_layer; i <= _e4; ++i) {
          { const int _e5 = n_profile;
          for (l = 1; l <= _e5; ++l) {
            k_ext_tot(l, i) = (k_ext_tot(l, i) + (aerosol_mix_ratio(l, i, j_mr) * aerosol_absorption(1, j)));
            k_scatter(l) = (aerosol_mix_ratio(l, i, j_mr) * aerosol_scattering(1, j));
            k_ext_scat(l, i) = (k_ext_scat(l, i) + k_scatter(l));
            phase_fnc(l, i, 1) = (phase_fnc(l, i, 1) + (k_scatter(l) * aerosol_phase_fnc(1, 1, j)));
          } }
        } }
      } else if ((((((n_order_phase == 1)) && ((i_aerosol_parametrization(j) == ip_aerosol_param_moist))) && l_rescale) && ((n_order_forward == 2)))) {
        { const int _e6 = last_layer;
        for (i = first_layer; i <= _e6; ++i) {
          { const int _e7 = n_profile;
          for (l = 1; l <= _e7; ++l) {
            i_pointer = i_humidity_pointer(l, i);
            weight_upper(l) = (((mean_rel_humidity(l, i) - humidities(i_pointer, j))) / delta_humidity);
            k_ext_tot(l, i) = (k_ext_tot(l, i) + (aerosol_mix_ratio(l, i, j_mr) * ((aerosol_absorption(i_pointer, j) + (weight_upper(l) * ((aerosol_absorption((i_pointer + 1), j) - aerosol_absorption(i_pointer, j))))))));
            k_scatter(l) = (aerosol_mix_ratio(l, i, j_mr) * ((aerosol_scattering(i_pointer, j) + (weight_upper(l) * ((aerosol_scattering((i_pointer + 1), j) - aerosol_scattering(i_pointer, j)))))));
            k_ext_scat(l, i) = (k_ext_scat(l, i) + k_scatter(l));
            asymmetry(l) = (aerosol_phase_fnc(i_pointer, 1, j) + (weight_upper(l) * ((aerosol_phase_fnc((i_pointer + 1), 1, j) - aerosol_phase_fnc(i_pointer, 1, j)))));
            ks_phf(l) = (k_scatter(l) * asymmetry(l));
            phase_fnc(l, i, 1) = (phase_fnc(l, i, 1) + ks_phf(l));
            forward_scatter(l, i) = (forward_scatter(l, i) + (ks_phf(l) * asymmetry(l)));
          } }
        } }
      } else if (((((n_order_phase == 1)) && ((i_aerosol_parametrization(j) == ip_aerosol_param_moist))) && (!l_rescale))) {
        { const int _e8 = last_layer;
        for (i = first_layer; i <= _e8; ++i) {
          { const int _e9 = n_profile;
          for (l = 1; l <= _e9; ++l) {
            i_pointer = i_humidity_pointer(l, i);
            weight_upper(l) = (((mean_rel_humidity(l, i) - humidities(i_pointer, j))) / delta_humidity);
            k_ext_tot(l, i) = (k_ext_tot(l, i) + (aerosol_mix_ratio(l, i, j_mr) * ((aerosol_absorption(i_pointer, j) + (weight_upper(l) * ((aerosol_absorption((i_pointer + 1), j) - aerosol_absorption(i_pointer, j))))))));
            k_scatter(l) = (aerosol_mix_ratio(l, i, j_mr) * ((aerosol_scattering(i_pointer, j) + (weight_upper(l) * ((aerosol_scattering((i_pointer + 1), j) - aerosol_scattering(i_pointer, j)))))));
            k_ext_scat(l, i) = (k_ext_scat(l, i) + k_scatter(l));
            phase_fnc(l, i, 1) = (phase_fnc(l, i, 1) + (k_scatter(l) * ((aerosol_phase_fnc(i_pointer, 1, j) + (weight_upper(l) * ((aerosol_phase_fnc((i_pointer + 1), 1, j) - aerosol_phase_fnc(i_pointer, 1, j))))))));
          } }
        } }
      } else if ((((((i_aerosol_parametrization(j) == ip_aerosol_param_dry)) || ((i_aerosol_parametrization(j) == ip_aerosol_param_phf_dry))) || ((i_aerosol_parametrization(j) == ip_aerosol_param_moist))) || ((i_aerosol_parametrization(j) == ip_aerosol_param_phf_moist)))) {
        l_use_hg_phf = ((l_henyey_greenstein_pf || ((i_aerosol_parametrization(j) == ip_aerosol_param_dry))) || ((i_aerosol_parametrization(j) == ip_aerosol_param_moist)));
        l_interpolate_hum = (((i_aerosol_parametrization(j) == ip_aerosol_param_moist)) || ((i_aerosol_parametrization(j) == ip_aerosol_param_phf_moist)));
        { const int _e10 = last_layer;
        for (i = first_layer; i <= _e10; ++i) {
          if (l_interpolate_hum) {
            { const int _e11 = n_profile;
            for (l = 1; l <= _e11; ++l) {
              i_pointer = i_humidity_pointer(l, i);
              weight_upper(l) = (((mean_rel_humidity(l, i) - humidities(i_pointer, j))) / delta_humidity);
            } }
            { const int _e12 = n_profile;
            for (l = 1; l <= _e12; ++l) {
              i_pointer = i_humidity_pointer(l, i);
              k_ext_tot(l, i) = (k_ext_tot(l, i) + (aerosol_mix_ratio(l, i, j_mr) * ((aerosol_absorption(i_pointer, j) + (weight_upper(l) * ((aerosol_absorption((i_pointer + 1), j) - aerosol_absorption(i_pointer, j))))))));
              k_scatter(l) = (aerosol_mix_ratio(l, i, j_mr) * ((aerosol_scattering(i_pointer, j) + (weight_upper(l) * ((aerosol_scattering((i_pointer + 1), j) - aerosol_scattering(i_pointer, j)))))));
              k_ext_scat(l, i) = (k_ext_scat(l, i) + k_scatter(l));
            } }
          } else {
            { const int _e13 = n_profile;
            for (l = 1; l <= _e13; ++l) {
              k_ext_tot(l, i) = (k_ext_tot(l, i) + (aerosol_mix_ratio(l, i, j_mr) * aerosol_absorption(1, j)));
              k_scatter(l) = (aerosol_mix_ratio(l, i, j_mr) * aerosol_scattering(1, j));
              k_ext_scat(l, i) = (k_ext_scat(l, i) + k_scatter(l));
            } }
          }
          if (l_use_hg_phf) {
            if (l_interpolate_hum) {
              { const int _e14 = n_profile;
              for (l = 1; l <= _e14; ++l) {
                i_pointer = i_humidity_pointer(l, i);
                asymmetry(l) = (aerosol_phase_fnc(i_pointer, 1, j) + (weight_upper(l) * ((aerosol_phase_fnc((i_pointer + 1), 1, j) - aerosol_phase_fnc(i_pointer, 1, j)))));
              } }
            } else {
              { const int _e15 = n_profile;
              for (l = 1; l <= _e15; ++l) {
                asymmetry(l) = aerosol_phase_fnc(1, 1, j);
              } }
            }
            { const int _e16 = n_profile;
            for (l = 1; l <= _e16; ++l) {
              phase_fnc(l, i, 1) = (phase_fnc(l, i, 1) + (k_scatter(l) * asymmetry(l)));
            } }
            if ((l_rescale || ((n_order_phase >= 2)))) {
              { const int _e17 = n_profile;
              for (l = 1; l <= _e17; ++l) {
                ks_phf(l) = (k_scatter(l) * asymmetry(l));
              } }
            }
            { const int _e18 = n_order_phase;
            for (ls = 2; ls <= _e18; ++ls) {
              { const int _e19 = n_profile;
              for (l = 1; l <= _e19; ++l) {
                ks_phf(l) = (ks_phf(l) * asymmetry(l));
                phase_fnc(l, i, ls) = (phase_fnc(l, i, ls) + ks_phf(l));
              } }
            } }
            if (l_rescale) {
              if ((n_order_forward == n_order_phase)) {
                { const int _e20 = n_profile;
                for (l = 1; l <= _e20; ++l) {
                  forward_scatter(l, i) = (forward_scatter(l, i) + ks_phf(l));
                } }
              } else if ((n_order_forward == (n_order_phase + 1))) {
                { const int _e21 = n_profile;
                for (l = 1; l <= _e21; ++l) {
                  forward_scatter(l, i) = (forward_scatter(l, i) + (ks_phf(l) * asymmetry(l)));
                } }
              } else {
                { const int _e22 = n_profile;
                for (l = 1; l <= _e22; ++l) {
                  forward_scatter(l, i) = (forward_scatter(l, i) + (k_scatter(l) * fipow(asymmetry(l), n_order_forward)));
                } }
              }
            }
          } else {
            { const int _e23 = n_order_phase;
            for (ls = 1; ls <= _e23; ++ls) {
              if (l_interpolate_hum) {
                { const int _e24 = n_profile;
                for (l = 1; l <= _e24; ++l) {
                  i_pointer = i_humidity_pointer(l, i);
                  phf_coeff(l) = (aerosol_phase_fnc(i_pointer, ls, j) + (weight_upper(l) * ((aerosol_phase_fnc((i_pointer + 1), ls, j) - aerosol_phase_fnc(i_pointer, ls, j)))));
                } }
              } else {
                { const int _e25 = n_profile;
                for (l = 1; l <= _e25; ++l) {
                  phf_coeff(l) = aerosol_phase_fnc(1, ls, j);
                } }
              }
              { const int _e26 = n_profile;
              for (l = 1; l <= _e26; ++l) {
                phase_fnc(l, i, ls) = (phase_fnc(l, i, ls) + (k_scatter(l) * phf_coeff(l)));
              } }
            } }
            if (l_rescale) {
              if (l_interpolate_hum) {
                { const int _e27 = n_profile;
                for (l = 1; l <= _e27; ++l) {
                  i_pointer = i_humidity_pointer(l, i);
                  phf_coeff(l) = (aerosol_phase_fnc(i_pointer, n_order_forward, j) + (weight_upper(l) * ((aerosol_phase_fnc((i_pointer + 1), n_order_forward, j) - aerosol_phase_fnc(i_pointer, n_order_forward, j)))));
                } }
              } else {
                { const int _e28 = n_profile;
                for (l = 1; l <= _e28; ++l) {
                  phf_coeff(l) = aerosol_phase_fnc(1, n_order_forward, j);
                } }
              }
              { const int _e29 = n_profile;
              for (l = 1; l <= _e29; ++l) {
                forward_scatter(l, i) = (forward_scatter(l, i) + (k_scatter(l) * phf_coeff(l)));
              } }
            }
          }
          if (l_solar_phf) {
            { const int _e30 = n_direction;
            for (id = 1; id <= _e30; ++id) {
              if (l_interpolate_hum) {
                { const int _e31 = n_profile;
                for (l = 1; l <= _e31; ++l) {
                  i_pointer = i_humidity_pointer(l, i);
                  phf_coeff(l) = (aerosol_phase_fnc(i_pointer, 1, j) + (weight_upper(l) * ((aerosol_phase_fnc((i_pointer + 1), 1, j) - aerosol_phase_fnc(i_pointer, 1, j)))));
                } }
              } else {
                { const int _e32 = n_profile;
                for (l = 1; l <= _e32; ++l) {
                  phf_coeff(l) = aerosol_phase_fnc(1, 1, j);
                } }
              }
              { const int _e33 = n_profile;
              for (l = 1; l <= _e33; ++l) {
                p_legendre_ls_m1(l) = 1.0e+00;
                p_legendre_ls(l) = cos_sol_view(l, id);
                phase_fnc_solar_tmp(l) = (1.0e+00 + ((phf_coeff(l) * p_legendre_ls(l)) * static_cast<double>(((2 * 1) + 1))));
              } }
              if (l_use_hg_phf) {
                { const int _e34 = n_profile;
                for (l = 1; l <= _e34; ++l) {
                  asymmetry(l) = phf_coeff(l);
                } }
              }
              { const int _e35 = n_order_phase_solar;
              for (ls = 2; ls <= _e35; ++ls) {
                cnst1 = (1.0e+00 - (1.0e+00 / static_cast<double>(ls)));
                { const int _e36 = n_profile;
                for (l = 1; l <= _e36; ++l) {
                  p_legendre_tmp(l) = p_legendre_ls(l);
                  p_legendre_ls(l) = (((((1.0e+00 + cnst1)) * p_legendre_ls(l)) * cos_sol_view(l, id)) - (cnst1 * p_legendre_ls_m1(l)));
                  p_legendre_ls_m1(l) = p_legendre_tmp(l);
                } }
                if (l_use_hg_phf) {
                  { const int _e37 = n_profile;
                  for (l = 1; l <= _e37; ++l) {
                    phf_coeff(l) = (phf_coeff(l) * asymmetry(l));
                  } }
                } else {
                  if (l_interpolate_hum) {
                    { const int _e38 = n_profile;
                    for (l = 1; l <= _e38; ++l) {
                      i_pointer = i_humidity_pointer(l, i);
                      phf_coeff(l) = (aerosol_phase_fnc(i_pointer, ls, j) + (weight_upper(l) * ((aerosol_phase_fnc((i_pointer + 1), ls, j) - aerosol_phase_fnc(i_pointer, ls, j)))));
                    } }
                  } else {
                    { const int _e39 = n_profile;
                    for (l = 1; l <= _e39; ++l) {
                      phf_coeff(l) = aerosol_phase_fnc(1, ls, j);
                    } }
                  }
                }
                { const int _e40 = n_profile;
                for (l = 1; l <= _e40; ++l) {
                  phase_fnc_solar_tmp(l) = (phase_fnc_solar_tmp(l) + ((phf_coeff(l) * static_cast<double>(((2 * ls) + 1))) * p_legendre_ls(l)));
                } }
              } }
              { const int _e41 = n_profile;
              for (l = 1; l <= _e41; ++l) {
                phase_fnc_solar(l, i, id) = (phase_fnc_solar(l, i, id) + (k_scatter(l) * phase_fnc_solar_tmp(l)));
              } }
            } }
            if (l_rescale) {
              if (l_use_hg_phf) {
                { const int _e42 = n_profile;
                for (l = 1; l <= _e42; ++l) {
                  phf_coeff(l) = (phf_coeff(l) * asymmetry(l));
                } }
              } else {
                ls = (n_order_phase_solar + 1);
                if (l_interpolate_hum) {
                  { const int _e43 = n_profile;
                  for (l = 1; l <= _e43; ++l) {
                    i_pointer = i_humidity_pointer(l, i);
                    phf_coeff(l) = (aerosol_phase_fnc(i_pointer, ls, j) + (weight_upper(l) * ((aerosol_phase_fnc((i_pointer + 1), ls, j) - aerosol_phase_fnc(i_pointer, ls, j)))));
                  } }
                } else {
                  { const int _e44 = n_profile;
                  for (l = 1; l <= _e44; ++l) {
                    phf_coeff(l) = aerosol_phase_fnc(1, ls, j);
                  } }
                }
              }
              { const int _e45 = n_profile;
              for (l = 1; l <= _e45; ++l) {
                forward_solar(l, i) = (forward_solar(l, i) + (k_scatter(l) * phf_coeff(l)));
              } }
            }
          }
        } }
      } else if ((i_aerosol_parametrization(j) == ip_aerosol_unparametrized)) {
        prsc_opt_prop(ierr, n_profile, first_layer, last_layer, l_rescale, n_order_forward, l_henyey_greenstein_pf, n_order_phase, p.p, density.p, n_opt_level_aerosol_prsc(j), &aerosol_pressure_prsc(1, 1, j), &aerosol_absorption_prsc(1, 1, j), &aerosol_scattering_prsc(1, 1, j), &aerosol_phase_fnc_prsc(1, 1, 1, j), k_ext_tot_comp.p, k_ext_scat_comp.p, phase_fnc_comp.p, forward_scatter_comp.p, forward_solar_comp.p, l_solar_phf, n_order_phase_solar, n_direction, cos_sol_view.p, phase_fnc_solar_comp.p, nd_profile, nd_radiance_profile, nd_layer, id_lt, id_lb, nd_direction, nd_profile_prsc, nd_opt_level_prsc, nd_phf_term_prsc, nd_max_order);
        { const int _e46 = last_layer;
        for (i = first_layer; i <= _e46; ++i) {
          { const int _e47 = n_profile;
          for (l = 1; l <= _e47; ++l) {
            k_ext_tot(l, i) = (k_ext_tot(l, i) + k_ext_tot_comp(l, i));
            k_ext_scat(l, i) = (k_ext_scat(l, i) + k_ext_scat_comp(l, i));
          } }
        } }
        { const int _e48 = n_order_phase;
        for (ls = 1; ls <= _e48; ++ls) {
          { const int _e49 = last_layer;
          for (i = first_layer; i <= _e49; ++i) {
            { const int _e50 = n_profile;
            for (l = 1; l <= _e50; ++l) {
              phase_fnc(l, i, ls) = (phase_fnc(l, i, ls) + phase_fnc_comp(l, i, ls));
            } }
          } }
        } }
        if (l_rescale) {
          { const int _e51 = last_layer;
          for (i = first_layer; i <= _e51; ++i) {
            { const int _e52 = n_profile;
            for (l = 1; l <= _e52; ++l) {
              forward_scatter(l, i) = (forward_scatter(l, i) + forward_scatter_comp(l, i));
            } }
          } }
        }
        if (l_solar_phf) {
          if (l_rescale) {
            { const int _e53 = last_layer;
            for (i = first_layer; i <= _e53; ++i) {
              { const int _e54 = n_profile;
              for (l = 1; l <= _e54; ++l) {
                forward_solar(l, i) = (forward_solar(l, i) + forward_solar_comp(l, i));
              } }
            } }
          }
          { const int _e55 = n_direction;
          for (id = 1; id <= _e55; ++id) {
            { const int _e56 = last_layer;
            for (i = first_layer; i <= _e56; ++i) {
              { const int _e57 = n_profile;
              for (l = 1; l <= _e57; ++l) {
                phase_fnc_solar(l, i, id) = (phase_fnc_solar(l, i, id) + phase_fnc_solar_comp(l, i, id));
              } }
            } }
          } }
        }
      } else {
        ierr = i_err_fatal;
        throw std::runtime_error("opt_prop_aerosol: error exit (ereport): " + ftrim(cmessage));
      }
    }
  } }
}

}  // namespace lfric::physics
