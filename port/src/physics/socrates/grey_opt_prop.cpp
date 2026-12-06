// grey_opt_prop (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/grey_opt_prop.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/opt_prop_aerosol.hpp"
#include "physics/socrates/opt_prop_ukca_aerosol.hpp"
#include "physics/socrates/circumsolar_fraction.hpp"
#include "physics/socrates/opt_prop_water_cloud.hpp"
#include "physics/socrates/opt_prop_ice_cloud.hpp"
#include "physics/socrates/opt_prop_inhom_corr_cairns.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_out.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

// grey_opt_prop (grey_opt_prop.f90 lines 34-1554)
void grey_opt_prop(int& ierr, strctrl& control, strout& radout, int i_band, int n_profile, int n_layer, double* p_p, double* t_p, double* density_p, int n_order_phase, lg l_solar_phf, int n_direction, double* cos_sol_view_p, int i_rayleigh_scheme, int n_gas_rayleigh, int* index_rayleigh_p, double rayleigh_coeff_tot, double* rayleigh_coeff_gas_p, double* gas_mix_ratio_p, lg l_continuum, int n_continuum, double* k_continuum_p, double* amount_continuum_p, int n_aerosol_mr, double* aerosol_mix_ratio_p, int* aerosol_mr_source_p, int* aerosol_mr_type_index_p, int* i_aerosol_parametrization_p, int* i_humidity_pointer_p, double* humidities_p, double delta_humidity, double* mean_rel_humidity_p, double* aerosol_absorption_p, double* aerosol_scattering_p, double* aerosol_phase_fnc_p, int n_ukca_mode, double* ukca_modal_mixr_p, double* ukca_absorption_p, double* ukca_scattering_p, double* ukca_asymmetry_p, int* n_opt_level_aerosol_prsc_p, double* aerosol_pressure_prsc_p, double* aerosol_absorption_prsc_p, double* aerosol_scattering_prsc_p, double* aerosol_phase_fnc_prsc_p, int* n_cloud_profile_p, int* i_cloud_profile_p, int n_cloud_top, int n_condensed, lg* l_cloud_cmp_p, int* i_phase_cmp_p, int* i_condensed_param_p, double* condensed_param_list_p, double* condensed_mix_ratio_p, double* condensed_dim_char_p, double* condensed_rel_var_dens_p, int n_cloud_type, int* i_cloud_type_p, int n_opt_level_drop_prsc, double* drop_pressure_prsc_p, double* drop_absorption_prsc_p, double* drop_scattering_prsc_p, double* drop_phase_fnc_prsc_p, int n_opt_level_ice_prsc, double* ice_pressure_prsc_p, double* ice_absorption_prsc_p, double* ice_scattering_prsc_p, double* ice_phase_fnc_prsc_p, str_ss_prop& ss_prop, double* frac_cloud_p, double* cloud_extinction_p, double* cloud_absorptivity_p, double* ls_cloud_extinction_p, double* ls_cloud_absorptivity_p, double* cnv_cloud_extinction_p, double* cnv_cloud_absorptivity_p, int nd_profile, int nd_radiance_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_continuum, int nd_species, int nd_aerosol_species, int nd_aerosol_mixratio, int nd_humidities, int nd_cloud_parameter, int nd_cloud_component, int nd_cloud_type, int nd_phase_term, int nd_phf_term_aerosol_prsc, int nd_phf_term_cloud_prsc, int nd_max_order, int nd_direction, int nd_ukca_mode, int nd_profile_aerosol_prsc, int nd_profile_cloud_prsc, int nd_opt_level_aerosol_prsc, int nd_opt_level_cloud_prsc) {
  using rad_pcf::i_err_fatal;
  using rad_pcf::ip_rayleigh_total;
  using rad_pcf::ip_rayleigh_custom;
  using rad_pcf::ip_cairns;
  using rad_pcf::ip_cloud_mcica;
  using rad_pcf::ip_cloud_type_si;
  using rad_pcf::ip_cloud_type_sw;
  using rad_pcf::ip_direct_csr_scaling;
  using rad_pcf::ip_phase_ice;
  using rad_pcf::ip_phase_water;
  using errormessagelength_mod::errormessagelength;
  Fa<double, 2> p(p_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> t(t_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> density(density_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> cos_sol_view(cos_sol_view_p, 1, nd_radiance_profile, 1, nd_direction);
  Fa<int, 1> index_rayleigh(index_rayleigh_p, 1, nd_species);
  Fa<double, 1> rayleigh_coeff_gas(rayleigh_coeff_gas_p, 1, nd_species);
  Fa<double, 3> gas_mix_ratio(gas_mix_ratio_p, 1, nd_profile, 1, nd_layer, 1, nd_species);
  Fa<double, 1> k_continuum(k_continuum_p, 1, nd_continuum);
  Fa<double, 3> amount_continuum(amount_continuum_p, 1, nd_profile, 1, nd_layer, 1, nd_continuum);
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
  Fa<double, 3> ukca_modal_mixr(ukca_modal_mixr_p, 1, nd_profile, 1, nd_layer, 1, std::max<int>(1, nd_ukca_mode));
  Fa<double, 3> ukca_absorption(ukca_absorption_p, 1, nd_profile, 1, nd_layer, 1, std::max<int>(1, nd_ukca_mode));
  Fa<double, 3> ukca_scattering(ukca_scattering_p, 1, nd_profile, 1, nd_layer, 1, std::max<int>(1, nd_ukca_mode));
  Fa<double, 3> ukca_asymmetry(ukca_asymmetry_p, 1, nd_profile, 1, nd_layer, 1, std::max<int>(1, nd_ukca_mode));
  Fa<int, 1> n_opt_level_aerosol_prsc(n_opt_level_aerosol_prsc_p, 1, nd_aerosol_species);
  Fa<double, 3> aerosol_pressure_prsc(aerosol_pressure_prsc_p, 1, nd_profile_aerosol_prsc, 1, nd_opt_level_aerosol_prsc, 1, nd_aerosol_species);
  Fa<double, 3> aerosol_absorption_prsc(aerosol_absorption_prsc_p, 1, nd_profile_aerosol_prsc, 1, nd_opt_level_aerosol_prsc, 1, nd_aerosol_species);
  Fa<double, 3> aerosol_scattering_prsc(aerosol_scattering_prsc_p, 1, nd_profile_aerosol_prsc, 1, nd_opt_level_aerosol_prsc, 1, nd_aerosol_species);
  Fa<double, 4> aerosol_phase_fnc_prsc(aerosol_phase_fnc_prsc_p, 1, nd_profile_aerosol_prsc, 1, nd_opt_level_aerosol_prsc, 1, nd_phf_term_aerosol_prsc, 1, nd_aerosol_species);
  Fa<int, 1> n_cloud_profile(n_cloud_profile_p, id_ct, nd_layer);
  Fa<int, 2> i_cloud_profile(i_cloud_profile_p, 1, nd_profile, id_ct, nd_layer);
  Fa<lg, 1> l_cloud_cmp(l_cloud_cmp_p, 1, nd_cloud_component);
  Fa<int, 1> i_phase_cmp(i_phase_cmp_p, 1, nd_cloud_component);
  Fa<int, 1> i_condensed_param(i_condensed_param_p, 1, nd_cloud_component);
  Fa<double, 2> condensed_param_list(condensed_param_list_p, 1, nd_cloud_parameter, 1, nd_cloud_component);
  Fa<double, 3> condensed_mix_ratio(condensed_mix_ratio_p, 1, nd_profile, id_ct, nd_layer, 1, nd_cloud_component);
  Fa<double, 3> condensed_dim_char(condensed_dim_char_p, 1, nd_profile, id_ct, nd_layer, 1, nd_cloud_component);
  Fa<double, 3> condensed_rel_var_dens(condensed_rel_var_dens_p, 1, nd_profile, id_ct, nd_layer, 1, nd_cloud_component);
  Fa<int, 1> i_cloud_type(i_cloud_type_p, 1, nd_cloud_component);
  Fa<double, 2> drop_pressure_prsc(drop_pressure_prsc_p, 1, nd_profile_cloud_prsc, 1, nd_opt_level_cloud_prsc);
  Fa<double, 2> drop_absorption_prsc(drop_absorption_prsc_p, 1, nd_profile_cloud_prsc, 1, nd_opt_level_cloud_prsc);
  Fa<double, 2> drop_scattering_prsc(drop_scattering_prsc_p, 1, nd_profile_cloud_prsc, 1, nd_opt_level_cloud_prsc);
  Fa<double, 3> drop_phase_fnc_prsc(drop_phase_fnc_prsc_p, 1, nd_profile_cloud_prsc, 1, nd_opt_level_cloud_prsc, 1, nd_phf_term_cloud_prsc);
  Fa<double, 2> ice_pressure_prsc(ice_pressure_prsc_p, 1, nd_profile_cloud_prsc, 1, nd_opt_level_cloud_prsc);
  Fa<double, 2> ice_absorption_prsc(ice_absorption_prsc_p, 1, nd_profile_cloud_prsc, 1, nd_opt_level_cloud_prsc);
  Fa<double, 2> ice_scattering_prsc(ice_scattering_prsc_p, 1, nd_profile_cloud_prsc, 1, nd_opt_level_cloud_prsc);
  Fa<double, 3> ice_phase_fnc_prsc(ice_phase_fnc_prsc_p, 1, nd_profile_cloud_prsc, 1, nd_opt_level_cloud_prsc, 1, nd_phf_term_cloud_prsc);
  Fa<double, 3> frac_cloud(frac_cloud_p, 1, nd_profile, id_ct, nd_layer, 1, nd_cloud_type);
  Fa<double, 2> cloud_extinction(cloud_extinction_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> cloud_absorptivity(cloud_absorptivity_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> ls_cloud_extinction(ls_cloud_extinction_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> ls_cloud_absorptivity(ls_cloud_absorptivity_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> cnv_cloud_extinction(cnv_cloud_extinction_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> cnv_cloud_absorptivity(cnv_cloud_absorptivity_p, 1, nd_profile, 1, nd_layer);
  constexpr double tiny_k = std::numeric_limits<double>::min();
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "GREY_OPT_PROP";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int id = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] int n_index = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> indx; indx.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 2> rayleigh_coeff; rayleigh_coeff.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 1> tmp_inv; tmp_inv.allocate(1, nd_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  if (l_solar_phf) {
    { const int _e1 = n_direction;
    for (id = 1; id <= _e1; ++id) {
      { const int _e2 = (n_cloud_top - 1);
      for (i = 1; i <= _e2; ++i) {
        { const int _e3 = n_profile;
        for (l = 1; l <= _e3; ++l) {
          ss_prop.phase_fnc_solar_clr(l, i, id) = 0.0;
        } }
      } }
      { const int _e4 = n_layer;
      for (i = n_cloud_top; i <= _e4; ++i) {
        { const int _e5 = n_profile;
        for (l = 1; l <= _e5; ++l) {
          ss_prop.phase_fnc_solar(l, i, id, 0) = 0.0;
        } }
      } }
    } }
    { const int _e6 = (n_cloud_top - 1);
    for (i = 1; i <= _e6; ++i) {
      { const int _e7 = n_profile;
      for (l = 1; l <= _e7; ++l) {
        ss_prop.forward_solar_clr(l, i) = 0.0;
      } }
    } }
    { const int _e8 = n_layer;
    for (i = n_cloud_top; i <= _e8; ++i) {
      { const int _e9 = n_profile;
      for (l = 1; l <= _e9; ++l) {
        ss_prop.forward_solar(l, i, 0) = 0.0;
      } }
    } }
  }
  if (control.l_rayleigh) {
    { const auto _c10 = i_rayleigh_scheme;
    if (_c10 == ip_rayleigh_total) {
      {
        const auto _l18 = fview(rayleigh_coeff.sec<2>(RG(1, n_profile, 1), RG(1, n_layer, 1)));
        for (int _i12 = 1; _i12 <= _l18.ext[1]; ++_i12)
          for (int _i11 = 1; _i11 <= _l18.ext[0]; ++_i11)
            _l18.at(_i11, _i12) = rayleigh_coeff_tot;
      }
    }
    else if (_c10 == ip_rayleigh_custom) {
      { const int _e19 = n_profile;
      for (l = 1; l <= _e19; ++l) {
        { const int _e20 = n_layer;
        for (i = 1; i <= _e20; ++i) {
          rayleigh_coeff(l, i) = [&]() { const auto _v28 = fview(rayleigh_coeff_gas.sec<1>(RG(1, n_gas_rayleigh, 1))); const auto _v29 = fview(index_rayleigh.sec<1>(RG(1, n_gas_rayleigh, 1))); double _acc = double(0); for (int _i21 = 1; _i21 <= _v28.ext[0]; ++_i21) { _acc = _acc + ((_v28.at(_i21) * gas_mix_ratio(l, i, _v29.at(_i21)))); } return _acc; }();
        } }
      } }
    }
    else {
      ierr = i_err_fatal;
      throw std::runtime_error("grey_opt_prop: error exit (ereport): " + ftrim(cmessage));
    }
    }
    if (control.l_rescale) {
      { const int _e30 = (n_cloud_top - 1);
      for (i = 1; i <= _e30; ++i) {
        { const int _e31 = n_profile;
        for (l = 1; l <= _e31; ++l) {
          ss_prop.k_grey_tot_clr(l, i) = 0.0;
          ss_prop.k_ext_scat_clr(l, i) = rayleigh_coeff(l, i);
          ss_prop.phase_fnc_clr(l, i, 1) = 0.0;
          ss_prop.forward_scatter_clr(l, i) = 0.0;
          ss_prop.forward_scatter_clr_csr(l, i) = 0.0;
        } }
      } }
      { const int _e32 = n_layer;
      for (i = n_cloud_top; i <= _e32; ++i) {
        { const int _e33 = n_profile;
        for (l = 1; l <= _e33; ++l) {
          ss_prop.k_grey_tot(l, i, 0) = 0.0;
          ss_prop.k_ext_scat(l, i, 0) = rayleigh_coeff(l, i);
          ss_prop.phase_fnc(l, i, 1, 0) = 0.0;
          ss_prop.forward_scatter(l, i, 0) = 0.0;
          ss_prop.forward_scatter_csr(l, i, 0) = 0.0;
        } }
      } }
    } else {
      { const int _e34 = (n_cloud_top - 1);
      for (i = 1; i <= _e34; ++i) {
        { const int _e35 = n_profile;
        for (l = 1; l <= _e35; ++l) {
          ss_prop.k_grey_tot_clr(l, i) = 0.0;
          ss_prop.k_ext_scat_clr(l, i) = rayleigh_coeff(l, i);
          ss_prop.phase_fnc_clr(l, i, 1) = 0.0;
        } }
      } }
      { const int _e36 = n_layer;
      for (i = n_cloud_top; i <= _e36; ++i) {
        { const int _e37 = n_profile;
        for (l = 1; l <= _e37; ++l) {
          ss_prop.k_grey_tot(l, i, 0) = 0.0;
          ss_prop.k_ext_scat(l, i, 0) = rayleigh_coeff(l, i);
          ss_prop.phase_fnc(l, i, 1, 0) = 0.0;
        } }
      } }
    }
    if ((n_order_phase >= 2)) {
      { const int _e38 = (n_cloud_top - 1);
      for (i = 1; i <= _e38; ++i) {
        { const int _e39 = n_profile;
        for (l = 1; l <= _e39; ++l) {
          ss_prop.phase_fnc_clr(l, i, 2) = (rayleigh_coeff(l, i) * 1.0e-01);
        } }
      } }
      { const int _e40 = n_layer;
      for (i = n_cloud_top; i <= _e40; ++i) {
        { const int _e41 = n_profile;
        for (l = 1; l <= _e41; ++l) {
          ss_prop.phase_fnc(l, i, 2, 0) = (rayleigh_coeff(l, i) * 1.0e-01);
        } }
      } }
      { const int _e42 = n_order_phase;
      for (ls = 3; ls <= _e42; ++ls) {
        { const int _e43 = (n_cloud_top - 1);
        for (i = 1; i <= _e43; ++i) {
          { const int _e44 = n_profile;
          for (l = 1; l <= _e44; ++l) {
            ss_prop.phase_fnc_clr(l, i, ls) = 0.0;
          } }
        } }
        { const int _e45 = n_layer;
        for (i = n_cloud_top; i <= _e45; ++i) {
          { const int _e46 = n_profile;
          for (l = 1; l <= _e46; ++l) {
            ss_prop.phase_fnc(l, i, ls, 0) = 0.0;
          } }
        } }
      } }
    }
    if (l_solar_phf) {
      { const int _e47 = n_direction;
      for (id = 1; id <= _e47; ++id) {
        { const int _e48 = (n_cloud_top - 1);
        for (i = 1; i <= _e48; ++i) {
          { const int _e49 = n_profile;
          for (l = 1; l <= _e49; ++l) {
            ss_prop.phase_fnc_solar_clr(l, i, id) = (ss_prop.phase_fnc_solar_clr(l, i, id) + ((rayleigh_coeff(l, i) * 0.75) * ((1.0 + fipow(cos_sol_view(l, id), 2)))));
          } }
        } }
        { const int _e50 = n_layer;
        for (i = n_cloud_top; i <= _e50; ++i) {
          { const int _e51 = n_profile;
          for (l = 1; l <= _e51; ++l) {
            ss_prop.phase_fnc_solar(l, i, id, 0) = (ss_prop.phase_fnc_solar(l, i, id, 0) + ((rayleigh_coeff(l, i) * 0.75) * ((1.0 + fipow(cos_sol_view(l, id), 2)))));
          } }
        } }
      } }
    }
  } else {
    if (control.l_rescale) {
      { const int _e52 = (n_cloud_top - 1);
      for (i = 1; i <= _e52; ++i) {
        { const int _e53 = n_profile;
        for (l = 1; l <= _e53; ++l) {
          ss_prop.k_grey_tot_clr(l, i) = 0.0;
          ss_prop.k_ext_scat_clr(l, i) = 0.0;
          ss_prop.phase_fnc_clr(l, i, 1) = 0.0;
          ss_prop.forward_scatter_clr(l, i) = 0.0;
          ss_prop.forward_scatter_clr_csr(l, i) = 0.0;
        } }
      } }
      { const int _e54 = n_layer;
      for (i = n_cloud_top; i <= _e54; ++i) {
        { const int _e55 = n_profile;
        for (l = 1; l <= _e55; ++l) {
          ss_prop.k_grey_tot(l, i, 0) = 0.0;
          ss_prop.k_ext_scat(l, i, 0) = 0.0;
          ss_prop.phase_fnc(l, i, 1, 0) = 0.0;
          ss_prop.forward_scatter(l, i, 0) = 0.0;
          ss_prop.forward_scatter_csr(l, i, 0) = 0.0;
        } }
      } }
    } else {
      { const int _e56 = (n_cloud_top - 1);
      for (i = 1; i <= _e56; ++i) {
        { const int _e57 = n_profile;
        for (l = 1; l <= _e57; ++l) {
          ss_prop.k_grey_tot_clr(l, i) = 0.0;
          ss_prop.k_ext_scat_clr(l, i) = 0.0;
          ss_prop.phase_fnc_clr(l, i, 1) = 0.0;
        } }
      } }
      { const int _e58 = n_layer;
      for (i = n_cloud_top; i <= _e58; ++i) {
        { const int _e59 = n_profile;
        for (l = 1; l <= _e59; ++l) {
          ss_prop.k_grey_tot(l, i, 0) = 0.0;
          ss_prop.k_ext_scat(l, i, 0) = 0.0;
          ss_prop.phase_fnc(l, i, 1, 0) = 0.0;
        } }
      } }
    }
    { const int _e60 = n_order_phase;
    for (ls = 2; ls <= _e60; ++ls) {
      { const int _e61 = (n_cloud_top - 1);
      for (i = 1; i <= _e61; ++i) {
        { const int _e62 = n_profile;
        for (l = 1; l <= _e62; ++l) {
          ss_prop.phase_fnc_clr(l, i, ls) = 0.0;
        } }
      } }
      { const int _e63 = n_layer;
      for (i = n_cloud_top; i <= _e63; ++i) {
        { const int _e64 = n_profile;
        for (l = 1; l <= _e64; ++l) {
          ss_prop.phase_fnc(l, i, ls, 0) = 0.0;
        } }
      } }
    } }
  }
  if (control.l_aerosol) {
    opt_prop_aerosol(ierr, n_profile, 1, (n_cloud_top - 1), n_order_phase, control.l_rescale, control.n_order_forward, control.l_henyey_greenstein_pf, n_aerosol_mr, aerosol_mix_ratio.p, aerosol_mr_source.p, aerosol_mr_type_index.p, i_aerosol_parametrization.p, i_humidity_pointer.p, humidities.p, delta_humidity, mean_rel_humidity.p, aerosol_absorption.p, aerosol_scattering.p, aerosol_phase_fnc.p, l_solar_phf, control.n_order_phase_solar, n_direction, cos_sol_view.p, p.p, density.p, n_opt_level_aerosol_prsc.p, aerosol_pressure_prsc.p, aerosol_absorption_prsc.p, aerosol_scattering_prsc.p, aerosol_phase_fnc_prsc.p, ss_prop.k_grey_tot_clr.p, ss_prop.k_ext_scat_clr.p, ss_prop.phase_fnc_clr.p, ss_prop.forward_scatter_clr.p, ss_prop.forward_solar_clr.p, ss_prop.phase_fnc_solar_clr.p, nd_profile, nd_radiance_profile, nd_layer, 1, nd_layer_clr, nd_aerosol_species, nd_aerosol_mixratio, nd_humidities, nd_phase_term, nd_max_order, nd_direction, nd_profile_aerosol_prsc, nd_opt_level_aerosol_prsc, nd_phf_term_aerosol_prsc);
    opt_prop_aerosol(ierr, n_profile, n_cloud_top, n_layer, n_order_phase, control.l_rescale, control.n_order_forward, control.l_henyey_greenstein_pf, n_aerosol_mr, aerosol_mix_ratio.p, aerosol_mr_source.p, aerosol_mr_type_index.p, i_aerosol_parametrization.p, i_humidity_pointer.p, humidities.p, delta_humidity, mean_rel_humidity.p, aerosol_absorption.p, aerosol_scattering.p, aerosol_phase_fnc.p, l_solar_phf, control.n_order_phase_solar, n_direction, cos_sol_view.p, p.p, density.p, n_opt_level_aerosol_prsc.p, aerosol_pressure_prsc.p, aerosol_absorption_prsc.p, aerosol_scattering_prsc.p, aerosol_phase_fnc_prsc.p, ss_prop.k_grey_tot.sec<2>(RG(ss_prop.k_grey_tot.lbound(1), ss_prop.k_grey_tot.ubound(1), 1), RG(ss_prop.k_grey_tot.lbound(2), ss_prop.k_grey_tot.ubound(2), 1), IX(0)).p, ss_prop.k_ext_scat.sec<2>(RG(ss_prop.k_ext_scat.lbound(1), ss_prop.k_ext_scat.ubound(1), 1), RG(ss_prop.k_ext_scat.lbound(2), ss_prop.k_ext_scat.ubound(2), 1), IX(0)).p, ss_prop.phase_fnc.sec<3>(RG(ss_prop.phase_fnc.lbound(1), ss_prop.phase_fnc.ubound(1), 1), RG(ss_prop.phase_fnc.lbound(2), ss_prop.phase_fnc.ubound(2), 1), RG(ss_prop.phase_fnc.lbound(3), ss_prop.phase_fnc.ubound(3), 1), IX(0)).p, ss_prop.forward_scatter.sec<2>(RG(ss_prop.forward_scatter.lbound(1), ss_prop.forward_scatter.ubound(1), 1), RG(ss_prop.forward_scatter.lbound(2), ss_prop.forward_scatter.ubound(2), 1), IX(0)).p, ss_prop.forward_solar.sec<2>(RG(ss_prop.forward_solar.lbound(1), ss_prop.forward_solar.ubound(1), 1), RG(ss_prop.forward_solar.lbound(2), ss_prop.forward_solar.ubound(2), 1), IX(0)).p, ss_prop.phase_fnc_solar.sec<3>(RG(ss_prop.phase_fnc_solar.lbound(1), ss_prop.phase_fnc_solar.ubound(1), 1), RG(ss_prop.phase_fnc_solar.lbound(2), ss_prop.phase_fnc_solar.ubound(2), 1), RG(ss_prop.phase_fnc_solar.lbound(3), ss_prop.phase_fnc_solar.ubound(3), 1), IX(0)).p, nd_profile, nd_radiance_profile, nd_layer, id_ct, nd_layer, nd_aerosol_species, nd_aerosol_mixratio, nd_humidities, nd_phase_term, nd_max_order, nd_direction, nd_profile_aerosol_prsc, nd_opt_level_aerosol_prsc, nd_phf_term_aerosol_prsc);
  }
  if (control.l_aerosol_mode) {
    opt_prop_ukca_aerosol(n_profile, 1, (n_cloud_top - 1), n_order_phase, control.l_rescale, control.n_order_forward, n_ukca_mode, ukca_modal_mixr.p, ukca_absorption.p, ukca_scattering.p, ukca_asymmetry.p, ss_prop.k_grey_tot_clr.p, ss_prop.k_ext_scat_clr.p, ss_prop.phase_fnc_clr.p, ss_prop.forward_scatter_clr.p, nd_profile, nd_layer, 1, nd_layer_clr, nd_ukca_mode, nd_max_order);
    opt_prop_ukca_aerosol(n_profile, n_cloud_top, n_layer, n_order_phase, control.l_rescale, control.n_order_forward, n_ukca_mode, ukca_modal_mixr.p, ukca_absorption.p, ukca_scattering.p, ukca_asymmetry.p, ss_prop.k_grey_tot.sec<2>(RG(ss_prop.k_grey_tot.lbound(1), ss_prop.k_grey_tot.ubound(1), 1), RG(ss_prop.k_grey_tot.lbound(2), ss_prop.k_grey_tot.ubound(2), 1), IX(0)).p, ss_prop.k_ext_scat.sec<2>(RG(ss_prop.k_ext_scat.lbound(1), ss_prop.k_ext_scat.ubound(1), 1), RG(ss_prop.k_ext_scat.lbound(2), ss_prop.k_ext_scat.ubound(2), 1), IX(0)).p, ss_prop.phase_fnc.sec<3>(RG(ss_prop.phase_fnc.lbound(1), ss_prop.phase_fnc.ubound(1), 1), RG(ss_prop.phase_fnc.lbound(2), ss_prop.phase_fnc.ubound(2), 1), RG(ss_prop.phase_fnc.lbound(3), ss_prop.phase_fnc.ubound(3), 1), IX(0)).p, ss_prop.forward_scatter.sec<2>(RG(ss_prop.forward_scatter.lbound(1), ss_prop.forward_scatter.ubound(1), 1), RG(ss_prop.forward_scatter.lbound(2), ss_prop.forward_scatter.ubound(2), 1), IX(0)).p, nd_profile, nd_layer, id_ct, nd_layer, nd_ukca_mode, nd_max_order);
  }
  if (control.l_aerosol_absorption_band) {
    { const int _e65 = (n_cloud_top - 1);
    for (i = 1; i <= _e65; ++i) {
      { const int _e66 = n_profile;
      for (l = 1; l <= _e66; ++l) {
        radout.aerosol_absorption_band(l, i, i_band) = ss_prop.k_grey_tot_clr(l, i);
      } }
    } }
    { const int _e67 = n_layer;
    for (i = n_cloud_top; i <= _e67; ++i) {
      { const int _e68 = n_profile;
      for (l = 1; l <= _e68; ++l) {
        radout.aerosol_absorption_band(l, i, i_band) = ss_prop.k_grey_tot(l, i, 0);
      } }
    } }
  }
  if (control.l_aerosol_scattering_band) {
    { const int _e69 = (n_cloud_top - 1);
    for (i = 1; i <= _e69; ++i) {
      { const int _e70 = n_profile;
      for (l = 1; l <= _e70; ++l) {
        radout.aerosol_scattering_band(l, i, i_band) = ss_prop.k_ext_scat_clr(l, i);
      } }
    } }
    { const int _e71 = n_layer;
    for (i = n_cloud_top; i <= _e71; ++i) {
      { const int _e72 = n_profile;
      for (l = 1; l <= _e72; ++l) {
        radout.aerosol_scattering_band(l, i, i_band) = ss_prop.k_ext_scat(l, i, 0);
      } }
    } }
    if (control.l_rayleigh) {
      { const int _e73 = n_layer;
      for (i = 1; i <= _e73; ++i) {
        { const int _e74 = n_profile;
        for (l = 1; l <= _e74; ++l) {
          radout.aerosol_scattering_band(l, i, i_band) = (radout.aerosol_scattering_band(l, i, i_band) - rayleigh_coeff(l, i));
        } }
      } }
    }
  }
  if (control.l_aerosol_asymmetry_band) {
    { const int _e75 = (n_cloud_top - 1);
    for (i = 1; i <= _e75; ++i) {
      { const int _e76 = n_profile;
      for (l = 1; l <= _e76; ++l) {
        radout.aerosol_asymmetry_band(l, i, i_band) = ss_prop.phase_fnc_clr(l, i, 1);
      } }
    } }
    { const int _e77 = n_layer;
    for (i = n_cloud_top; i <= _e77; ++i) {
      { const int _e78 = n_profile;
      for (l = 1; l <= _e78; ++l) {
        radout.aerosol_asymmetry_band(l, i, i_band) = ss_prop.phase_fnc(l, i, 1, 0);
      } }
    } }
  }
  if (l_continuum) {
    { const int _e79 = n_continuum;
    for (j = 1; j <= _e79; ++j) {
      { const int _e80 = (n_cloud_top - 1);
      for (i = 1; i <= _e80; ++i) {
        { const int _e81 = n_profile;
        for (l = 1; l <= _e81; ++l) {
          ss_prop.k_grey_tot_clr(l, i) = (ss_prop.k_grey_tot_clr(l, i) + (k_continuum(j) * amount_continuum(l, i, j)));
        } }
      } }
      { const int _e82 = n_layer;
      for (i = n_cloud_top; i <= _e82; ++i) {
        { const int _e83 = n_profile;
        for (l = 1; l <= _e83; ++l) {
          ss_prop.k_grey_tot(l, i, 0) = (ss_prop.k_grey_tot(l, i, 0) + (k_continuum(j) * amount_continuum(l, i, j)));
        } }
      } }
    } }
  }
  { const int _e84 = (n_cloud_top - 1);
  for (i = 1; i <= _e84; ++i) {
    { const int _e85 = n_profile;
    for (l = 1; l <= _e85; ++l) {
      ss_prop.k_grey_tot_clr(l, i) = (ss_prop.k_grey_tot_clr(l, i) + ss_prop.k_ext_scat_clr(l, i));
    } }
  } }
  { const int _e86 = n_layer;
  for (i = n_cloud_top; i <= _e86; ++i) {
    { const int _e87 = n_profile;
    for (l = 1; l <= _e87; ++l) {
      ss_prop.k_grey_tot(l, i, 0) = (ss_prop.k_grey_tot(l, i, 0) + ss_prop.k_ext_scat(l, i, 0));
    } }
  } }
  if ((!control.l_cloud)) {
    if (control.l_rescale) {
      { const int _e88 = (n_cloud_top - 1);
      for (i = 1; i <= _e88; ++i) {
        n_index = 0;
        { const int _e89 = n_profile;
        for (l = 1; l <= _e89; ++l) {
          if ((ss_prop.k_ext_scat_clr(l, i) > tiny_k)) {
            n_index = (n_index + 1);
            indx(n_index) = l;
          }
        } }
        { const int _e90 = n_index;
        for (l = 1; l <= _e90; ++l) {
          tmp_inv(l) = (1.0 / ss_prop.k_ext_scat_clr(indx(l), i));
          ss_prop.forward_scatter_clr(indx(l), i) = (ss_prop.forward_scatter_clr(indx(l), i) * tmp_inv(l));
          { const int _e91 = n_order_phase;
          for (ls = 1; ls <= _e91; ++ls) {
            ss_prop.phase_fnc_clr(indx(l), i, ls) = (ss_prop.phase_fnc_clr(indx(l), i, ls) * tmp_inv(l));
          } }
        } }
        if ((control.i_direct_tau == ip_direct_csr_scaling)) {
          circumsolar_fraction(n_index, indx.p, control.half_angle, ss_prop.phase_fnc_clr.sec<1>(RG(ss_prop.phase_fnc_clr.lbound(1), ss_prop.phase_fnc_clr.ubound(1), 1), IX(i), IX(1)).p, ss_prop.forward_scatter_clr_csr.sec<1>(RG(ss_prop.forward_scatter_clr_csr.lbound(1), ss_prop.forward_scatter_clr_csr.ubound(1), 1), IX(i)).p, nd_profile);
        }
      } }
      { const int _e92 = n_layer;
      for (i = n_cloud_top; i <= _e92; ++i) {
        n_index = 0;
        { const int _e93 = n_profile;
        for (l = 1; l <= _e93; ++l) {
          if ((ss_prop.k_ext_scat(l, i, 0) > tiny_k)) {
            n_index = (n_index + 1);
            indx(n_index) = l;
          }
        } }
        { const int _e94 = n_index;
        for (l = 1; l <= _e94; ++l) {
          tmp_inv(l) = (1.0 / ss_prop.k_ext_scat(indx(l), i, 0));
          ss_prop.forward_scatter(indx(l), i, 0) = (ss_prop.forward_scatter(indx(l), i, 0) * tmp_inv(l));
          { const int _e95 = n_order_phase;
          for (ls = 1; ls <= _e95; ++ls) {
            ss_prop.phase_fnc(indx(l), i, ls, 0) = (ss_prop.phase_fnc(indx(l), i, ls, 0) * tmp_inv(l));
          } }
        } }
        if ((control.i_direct_tau == ip_direct_csr_scaling)) {
          circumsolar_fraction(n_index, indx.p, control.half_angle, ss_prop.phase_fnc.sec<1>(RG(ss_prop.phase_fnc.lbound(1), ss_prop.phase_fnc.ubound(1), 1), IX(i), IX(1), IX(0)).p, ss_prop.forward_scatter_csr.sec<1>(RG(ss_prop.forward_scatter_csr.lbound(1), ss_prop.forward_scatter_csr.ubound(1), 1), IX(i), IX(0)).p, nd_profile);
        }
      } }
    } else {
      { const int _e96 = n_order_phase;
      for (ls = 1; ls <= _e96; ++ls) {
        { const int _e97 = (n_cloud_top - 1);
        for (i = 1; i <= _e97; ++i) {
          { const int _e98 = n_profile;
          for (l = 1; l <= _e98; ++l) {
            if ((ss_prop.k_ext_scat_clr(l, i) > tiny_k)) {
              ss_prop.phase_fnc_clr(l, i, ls) = (ss_prop.phase_fnc_clr(l, i, ls) / ss_prop.k_ext_scat_clr(l, i));
            }
          } }
        } }
        { const int _e99 = n_layer;
        for (i = n_cloud_top; i <= _e99; ++i) {
          { const int _e100 = n_profile;
          for (l = 1; l <= _e100; ++l) {
            if ((ss_prop.k_ext_scat(l, i, 0) > tiny_k)) {
              ss_prop.phase_fnc(l, i, ls, 0) = (ss_prop.phase_fnc(l, i, ls, 0) / ss_prop.k_ext_scat(l, i, 0));
            }
          } }
        } }
      } }
    }
    if (l_solar_phf) {
      { const int _e101 = (n_cloud_top - 1);
      for (i = 1; i <= _e101; ++i) {
        { const int _e102 = n_profile;
        for (l = 1; l <= _e102; ++l) {
          if ((ss_prop.k_ext_scat_clr(l, i) > tiny_k)) {
            ss_prop.forward_solar_clr(l, i) = (ss_prop.forward_solar_clr(l, i) / ss_prop.k_ext_scat_clr(l, i));
          }
        } }
      } }
      { const int _e103 = n_layer;
      for (i = n_cloud_top; i <= _e103; ++i) {
        { const int _e104 = n_profile;
        for (l = 1; l <= _e104; ++l) {
          if ((ss_prop.k_ext_scat(l, i, 0) > tiny_k)) {
            ss_prop.forward_solar(l, i, 0) = (ss_prop.forward_solar(l, i, 0) / ss_prop.k_ext_scat(l, i, 0));
          }
        } }
      } }
      { const int _e105 = n_direction;
      for (id = 1; id <= _e105; ++id) {
        { const int _e106 = (n_cloud_top - 1);
        for (i = 1; i <= _e106; ++i) {
          { const int _e107 = n_profile;
          for (l = 1; l <= _e107; ++l) {
            if ((ss_prop.k_ext_scat_clr(l, i) > tiny_k)) {
              ss_prop.phase_fnc_solar_clr(l, i, id) = (ss_prop.phase_fnc_solar_clr(l, i, id) / ss_prop.k_ext_scat_clr(l, i));
            }
          } }
        } }
        { const int _e108 = n_layer;
        for (i = n_cloud_top; i <= _e108; ++i) {
          { const int _e109 = n_profile;
          for (l = 1; l <= _e109; ++l) {
            if ((ss_prop.k_ext_scat(l, i, 0) > tiny_k)) {
              ss_prop.phase_fnc_solar(l, i, id, 0) = (ss_prop.phase_fnc_solar(l, i, id, 0) / ss_prop.k_ext_scat(l, i, 0));
            }
          } }
        } }
      } }
    }
    return;
  }
  { const int _e110 = n_cloud_type;
  for (k = 1; k <= _e110; ++k) {
    { const int _e111 = n_layer;
    for (i = n_cloud_top; i <= _e111; ++i) {
      { const int _e112 = n_profile;
      for (l = 1; l <= _e112; ++l) {
        ss_prop.k_grey_tot(l, i, k) = ss_prop.k_grey_tot(l, i, 0);
        ss_prop.k_ext_scat(l, i, k) = ss_prop.k_ext_scat(l, i, 0);
        ss_prop.forward_scatter(l, i, k) = ss_prop.forward_scatter(l, i, 0);
        ss_prop.forward_scatter_csr(l, i, k) = ss_prop.forward_scatter_csr(l, i, 0);
      } }
      { const int _e113 = n_order_phase;
      for (ls = 1; ls <= _e113; ++ls) {
        { const int _e114 = n_profile;
        for (l = 1; l <= _e114; ++l) {
          ss_prop.phase_fnc(l, i, ls, k) = ss_prop.phase_fnc(l, i, ls, 0);
        } }
      } }
    } }
    if (l_solar_phf) {
      { const int _e115 = n_layer;
      for (i = n_cloud_top; i <= _e115; ++i) {
        { const int _e116 = n_profile;
        for (l = 1; l <= _e116; ++l) {
          ss_prop.forward_solar(l, i, k) = ss_prop.forward_solar(l, i, 0);
        } }
      } }
      { const int _e117 = n_direction;
      for (id = 1; id <= _e117; ++id) {
        { const int _e118 = n_layer;
        for (i = n_cloud_top; i <= _e118; ++i) {
          { const int _e119 = n_profile;
          for (l = 1; l <= _e119; ++l) {
            ss_prop.phase_fnc_solar(l, i, id, k) = ss_prop.phase_fnc_solar(l, i, id, 0);
          } }
        } }
      } }
    }
  } }
  if (((control.i_cloud == ip_cloud_mcica) && (!control.l_avg_phase_fnc))) {
    { const int _e120 = n_layer;
    for (i = n_cloud_top; i <= _e120; ++i) {
      { const int _e121 = n_order_phase;
      for (ls = 1; ls <= _e121; ++ls) {
        { const int _e122 = n_profile;
        for (l = 1; l <= _e122; ++l) {
          ss_prop.phase_fnc_no_cloud(l, i, ls) = ss_prop.phase_fnc(l, i, ls, 0);
        } }
      } }
    } }
    if (control.l_rescale) {
      { const int _e123 = n_layer;
      for (i = n_cloud_top; i <= _e123; ++i) {
        { const int _e124 = n_profile;
        for (l = 1; l <= _e124; ++l) {
          ss_prop.forward_scatter_no_cloud(l, i) = ss_prop.forward_scatter(l, i, 0);
        } }
      } }
    }
  }
  if (control.l_cloud_extinction) {
    { const int _e125 = n_layer;
    for (i = 1; i <= _e125; ++i) {
      { const int _e126 = n_profile;
      for (l = 1; l <= _e126; ++l) {
        cloud_extinction(l, i) = 0.0;
      } }
    } }
  }
  if (control.l_cloud_absorptivity) {
    { const int _e127 = n_layer;
    for (i = 1; i <= _e127; ++i) {
      { const int _e128 = n_profile;
      for (l = 1; l <= _e128; ++l) {
        cloud_absorptivity(l, i) = 0.0;
      } }
    } }
  }
  if (control.l_ls_cloud_extinction) {
    { const int _e129 = n_layer;
    for (i = 1; i <= _e129; ++i) {
      { const int _e130 = n_profile;
      for (l = 1; l <= _e130; ++l) {
        ls_cloud_extinction(l, i) = 0.0;
      } }
    } }
  }
  if (control.l_ls_cloud_absorptivity) {
    { const int _e131 = n_layer;
    for (i = 1; i <= _e131; ++i) {
      { const int _e132 = n_profile;
      for (l = 1; l <= _e132; ++l) {
        ls_cloud_absorptivity(l, i) = 0.0;
      } }
    } }
  }
  if (control.l_cnv_cloud_extinction) {
    { const int _e133 = n_layer;
    for (i = 1; i <= _e133; ++i) {
      { const int _e134 = n_profile;
      for (l = 1; l <= _e134; ++l) {
        cnv_cloud_extinction(l, i) = 0.0;
      } }
    } }
  }
  if (control.l_cnv_cloud_absorptivity) {
    { const int _e135 = n_layer;
    for (i = 1; i <= _e135; ++i) {
      { const int _e136 = n_profile;
      for (l = 1; l <= _e136; ++l) {
        cnv_cloud_absorptivity(l, i) = 0.0;
      } }
    } }
  }
  { const int _e137 = n_condensed;
  for (k = 1; k <= _e137; ++k) {
    if (l_cloud_cmp(k)) {
      if ((i_phase_cmp(k) == ip_phase_water)) {
        opt_prop_water_cloud(ierr, n_profile, n_layer, n_cloud_top, n_cloud_profile.p, i_cloud_profile.p, n_order_phase, control.l_rescale, control.n_order_forward, control.l_henyey_greenstein_pf, l_solar_phf, control.l_lanczos, control.n_order_phase_solar, n_direction, cos_sol_view.p, i_condensed_param(k), condensed_param_list.sec<1>(RG(condensed_param_list.lbound(1), condensed_param_list.ubound(1), 1), IX(k)).p, condensed_mix_ratio.sec<2>(RG(condensed_mix_ratio.lbound(1), condensed_mix_ratio.ubound(1), 1), RG(condensed_mix_ratio.lbound(2), condensed_mix_ratio.ubound(2), 1), IX(k)).p, condensed_dim_char.sec<2>(RG(condensed_dim_char.lbound(1), condensed_dim_char.ubound(1), 1), RG(condensed_dim_char.lbound(2), condensed_dim_char.ubound(2), 1), IX(k)).p, p.p, density.p, n_opt_level_drop_prsc, drop_pressure_prsc.p, drop_absorption_prsc.p, drop_scattering_prsc.p, drop_phase_fnc_prsc.p, ss_prop.k_ext_tot_cloud_comp.sec<2>(RG(ss_prop.k_ext_tot_cloud_comp.lbound(1), ss_prop.k_ext_tot_cloud_comp.ubound(1), 1), RG(ss_prop.k_ext_tot_cloud_comp.lbound(2), ss_prop.k_ext_tot_cloud_comp.ubound(2), 1), IX(k)).p, ss_prop.k_ext_scat_cloud_comp.sec<2>(RG(ss_prop.k_ext_scat_cloud_comp.lbound(1), ss_prop.k_ext_scat_cloud_comp.ubound(1), 1), RG(ss_prop.k_ext_scat_cloud_comp.lbound(2), ss_prop.k_ext_scat_cloud_comp.ubound(2), 1), IX(k)).p, ss_prop.phase_fnc_cloud_comp.sec<3>(RG(ss_prop.phase_fnc_cloud_comp.lbound(1), ss_prop.phase_fnc_cloud_comp.ubound(1), 1), RG(ss_prop.phase_fnc_cloud_comp.lbound(2), ss_prop.phase_fnc_cloud_comp.ubound(2), 1), RG(ss_prop.phase_fnc_cloud_comp.lbound(3), ss_prop.phase_fnc_cloud_comp.ubound(3), 1), IX(k)).p, ss_prop.forward_scatter_cloud_comp.sec<2>(RG(ss_prop.forward_scatter_cloud_comp.lbound(1), ss_prop.forward_scatter_cloud_comp.ubound(1), 1), RG(ss_prop.forward_scatter_cloud_comp.lbound(2), ss_prop.forward_scatter_cloud_comp.ubound(2), 1), IX(k)).p, ss_prop.forward_solar_cloud_comp.sec<2>(RG(ss_prop.forward_solar_cloud_comp.lbound(1), ss_prop.forward_solar_cloud_comp.ubound(1), 1), RG(ss_prop.forward_solar_cloud_comp.lbound(2), ss_prop.forward_solar_cloud_comp.ubound(2), 1), IX(k)).p, ss_prop.phase_fnc_solar_cloud_comp.sec<3>(RG(ss_prop.phase_fnc_solar_cloud_comp.lbound(1), ss_prop.phase_fnc_solar_cloud_comp.ubound(1), 1), RG(ss_prop.phase_fnc_solar_cloud_comp.lbound(2), ss_prop.phase_fnc_solar_cloud_comp.ubound(2), 1), RG(ss_prop.phase_fnc_solar_cloud_comp.lbound(3), ss_prop.phase_fnc_solar_cloud_comp.ubound(3), 1), IX(k)).p, nd_profile, nd_radiance_profile, nd_layer, id_ct, nd_direction, nd_phf_term_cloud_prsc, nd_max_order, nd_cloud_parameter, nd_profile_cloud_prsc, nd_opt_level_cloud_prsc);
      } else if ((i_phase_cmp(k) == ip_phase_ice)) {
        opt_prop_ice_cloud(ierr, n_profile, n_layer, n_cloud_top, n_cloud_profile.p, i_cloud_profile.p, n_order_phase, control.l_rescale, control.n_order_forward, control.l_henyey_greenstein_pf, l_solar_phf, control.l_lanczos, control.n_order_phase_solar, n_direction, cos_sol_view.p, i_condensed_param(k), condensed_param_list.sec<1>(RG(condensed_param_list.lbound(1), condensed_param_list.ubound(1), 1), IX(k)).p, condensed_mix_ratio.sec<2>(RG(condensed_mix_ratio.lbound(1), condensed_mix_ratio.ubound(1), 1), RG(condensed_mix_ratio.lbound(2), condensed_mix_ratio.ubound(2), 1), IX(k)).p, condensed_dim_char.sec<2>(RG(condensed_dim_char.lbound(1), condensed_dim_char.ubound(1), 1), RG(condensed_dim_char.lbound(2), condensed_dim_char.ubound(2), 1), IX(k)).p, p.p, t.p, density.p, n_opt_level_ice_prsc, ice_pressure_prsc.p, ice_absorption_prsc.p, ice_scattering_prsc.p, ice_phase_fnc_prsc.p, ss_prop.k_ext_tot_cloud_comp.sec<2>(RG(ss_prop.k_ext_tot_cloud_comp.lbound(1), ss_prop.k_ext_tot_cloud_comp.ubound(1), 1), RG(ss_prop.k_ext_tot_cloud_comp.lbound(2), ss_prop.k_ext_tot_cloud_comp.ubound(2), 1), IX(k)).p, ss_prop.k_ext_scat_cloud_comp.sec<2>(RG(ss_prop.k_ext_scat_cloud_comp.lbound(1), ss_prop.k_ext_scat_cloud_comp.ubound(1), 1), RG(ss_prop.k_ext_scat_cloud_comp.lbound(2), ss_prop.k_ext_scat_cloud_comp.ubound(2), 1), IX(k)).p, ss_prop.phase_fnc_cloud_comp.sec<3>(RG(ss_prop.phase_fnc_cloud_comp.lbound(1), ss_prop.phase_fnc_cloud_comp.ubound(1), 1), RG(ss_prop.phase_fnc_cloud_comp.lbound(2), ss_prop.phase_fnc_cloud_comp.ubound(2), 1), RG(ss_prop.phase_fnc_cloud_comp.lbound(3), ss_prop.phase_fnc_cloud_comp.ubound(3), 1), IX(k)).p, ss_prop.forward_scatter_cloud_comp.sec<2>(RG(ss_prop.forward_scatter_cloud_comp.lbound(1), ss_prop.forward_scatter_cloud_comp.ubound(1), 1), RG(ss_prop.forward_scatter_cloud_comp.lbound(2), ss_prop.forward_scatter_cloud_comp.ubound(2), 1), IX(k)).p, ss_prop.forward_solar_cloud_comp.sec<2>(RG(ss_prop.forward_solar_cloud_comp.lbound(1), ss_prop.forward_solar_cloud_comp.ubound(1), 1), RG(ss_prop.forward_solar_cloud_comp.lbound(2), ss_prop.forward_solar_cloud_comp.ubound(2), 1), IX(k)).p, ss_prop.phase_fnc_solar_cloud_comp.sec<3>(RG(ss_prop.phase_fnc_solar_cloud_comp.lbound(1), ss_prop.phase_fnc_solar_cloud_comp.ubound(1), 1), RG(ss_prop.phase_fnc_solar_cloud_comp.lbound(2), ss_prop.phase_fnc_solar_cloud_comp.ubound(2), 1), RG(ss_prop.phase_fnc_solar_cloud_comp.lbound(3), ss_prop.phase_fnc_solar_cloud_comp.ubound(3), 1), IX(k)).p, nd_profile, nd_radiance_profile, nd_layer, id_ct, nd_direction, nd_phf_term_cloud_prsc, nd_max_order, nd_cloud_parameter, nd_profile_cloud_prsc, nd_opt_level_cloud_prsc);
      }
      if ((control.i_inhom == ip_cairns)) {
        opt_prop_inhom_corr_cairns(n_layer, n_cloud_top, n_cloud_profile.p, i_cloud_profile.p, control.l_rescale, control.n_order_forward, condensed_rel_var_dens.sec<2>(RG(condensed_rel_var_dens.lbound(1), condensed_rel_var_dens.ubound(1), 1), RG(condensed_rel_var_dens.lbound(2), condensed_rel_var_dens.ubound(2), 1), IX(k)).p, ss_prop.k_ext_tot_cloud_comp.sec<2>(RG(ss_prop.k_ext_tot_cloud_comp.lbound(1), ss_prop.k_ext_tot_cloud_comp.ubound(1), 1), RG(ss_prop.k_ext_tot_cloud_comp.lbound(2), ss_prop.k_ext_tot_cloud_comp.ubound(2), 1), IX(k)).p, ss_prop.k_ext_scat_cloud_comp.sec<2>(RG(ss_prop.k_ext_scat_cloud_comp.lbound(1), ss_prop.k_ext_scat_cloud_comp.ubound(1), 1), RG(ss_prop.k_ext_scat_cloud_comp.lbound(2), ss_prop.k_ext_scat_cloud_comp.ubound(2), 1), IX(k)).p, ss_prop.phase_fnc_cloud_comp.sec<3>(RG(ss_prop.phase_fnc_cloud_comp.lbound(1), ss_prop.phase_fnc_cloud_comp.ubound(1), 1), RG(ss_prop.phase_fnc_cloud_comp.lbound(2), ss_prop.phase_fnc_cloud_comp.ubound(2), 1), RG(ss_prop.phase_fnc_cloud_comp.lbound(3), ss_prop.phase_fnc_cloud_comp.ubound(3), 1), IX(k)).p, ss_prop.forward_scatter_cloud_comp.sec<2>(RG(ss_prop.forward_scatter_cloud_comp.lbound(1), ss_prop.forward_scatter_cloud_comp.ubound(1), 1), RG(ss_prop.forward_scatter_cloud_comp.lbound(2), ss_prop.forward_scatter_cloud_comp.ubound(2), 1), IX(k)).p, nd_profile, nd_layer, id_ct);
      }
      if (((control.i_cloud != ip_cloud_mcica) || control.l_avg_phase_fnc)) {
        if (control.l_rescale) {
          { const int _e138 = n_layer;
          for (i = n_cloud_top; i <= _e138; ++i) {
            { const int _e139 = n_cloud_profile(i);
            for (ll = 1; ll <= _e139; ++ll) {
              l = i_cloud_profile(ll, i);
              ss_prop.k_grey_tot(l, i, i_cloud_type(k)) = (ss_prop.k_grey_tot(l, i, i_cloud_type(k)) + ss_prop.k_ext_tot_cloud_comp(l, i, k));
              ss_prop.k_ext_scat(l, i, i_cloud_type(k)) = (ss_prop.k_ext_scat(l, i, i_cloud_type(k)) + ss_prop.k_ext_scat_cloud_comp(l, i, k));
              { const int _e140 = n_order_phase;
              for (ls = 1; ls <= _e140; ++ls) {
                ss_prop.phase_fnc(l, i, ls, i_cloud_type(k)) = (ss_prop.phase_fnc(l, i, ls, i_cloud_type(k)) + ss_prop.phase_fnc_cloud_comp(l, i, ls, k));
              } }
              ss_prop.forward_scatter(l, i, i_cloud_type(k)) = (ss_prop.forward_scatter(l, i, i_cloud_type(k)) + ss_prop.forward_scatter_cloud_comp(l, i, k));
            } }
          } }
        } else {
          { const int _e141 = n_layer;
          for (i = n_cloud_top; i <= _e141; ++i) {
            { const int _e142 = n_cloud_profile(i);
            for (ll = 1; ll <= _e142; ++ll) {
              l = i_cloud_profile(ll, i);
              ss_prop.k_grey_tot(l, i, i_cloud_type(k)) = (ss_prop.k_grey_tot(l, i, i_cloud_type(k)) + ss_prop.k_ext_tot_cloud_comp(l, i, k));
              ss_prop.k_ext_scat(l, i, i_cloud_type(k)) = (ss_prop.k_ext_scat(l, i, i_cloud_type(k)) + ss_prop.k_ext_scat_cloud_comp(l, i, k));
              { const int _e143 = n_order_phase;
              for (ls = 1; ls <= _e143; ++ls) {
                ss_prop.phase_fnc(l, i, ls, i_cloud_type(k)) = (ss_prop.phase_fnc(l, i, ls, i_cloud_type(k)) + ss_prop.phase_fnc_cloud_comp(l, i, ls, k));
              } }
            } }
          } }
        }
        if (l_solar_phf) {
          { const int _e144 = n_layer;
          for (i = n_cloud_top; i <= _e144; ++i) {
            { const int _e145 = n_cloud_profile(i);
            for (ll = 1; ll <= _e145; ++ll) {
              l = i_cloud_profile(ll, i);
              ss_prop.forward_solar(l, i, i_cloud_type(k)) = (ss_prop.forward_solar(l, i, i_cloud_type(k)) + ss_prop.forward_solar_cloud_comp(l, i, k));
            } }
          } }
          { const int _e146 = n_layer;
          for (i = n_cloud_top; i <= _e146; ++i) {
            { const int _e147 = n_direction;
            for (id = 1; id <= _e147; ++id) {
              { const int _e148 = n_cloud_profile(i);
              for (ll = 1; ll <= _e148; ++ll) {
                l = i_cloud_profile(ll, i);
                ss_prop.phase_fnc_solar(l, i, id, i_cloud_type(k)) = (ss_prop.phase_fnc_solar(l, i, id, i_cloud_type(k)) + ss_prop.phase_fnc_solar_cloud_comp(l, i, id, k));
              } }
            } }
          } }
        }
      }
      if (control.l_cloud_extinction) {
        { const int _e149 = n_layer;
        for (i = n_cloud_top; i <= _e149; ++i) {
          { const int _e150 = n_cloud_profile(i);
          for (ll = 1; ll <= _e150; ++ll) {
            l = i_cloud_profile(ll, i);
            cloud_extinction(l, i) = (cloud_extinction(l, i) + (ss_prop.k_ext_tot_cloud_comp(l, i, k) * frac_cloud(l, i, i_cloud_type(k))));
          } }
        } }
      }
      if (control.l_cloud_absorptivity) {
        { const int _e151 = n_layer;
        for (i = n_cloud_top; i <= _e151; ++i) {
          { const int _e152 = n_cloud_profile(i);
          for (ll = 1; ll <= _e152; ++ll) {
            l = i_cloud_profile(ll, i);
            cloud_absorptivity(l, i) = (cloud_absorptivity(l, i) + (((ss_prop.k_ext_tot_cloud_comp(l, i, k) - ss_prop.k_ext_scat_cloud_comp(l, i, k))) * frac_cloud(l, i, i_cloud_type(k))));
          } }
        } }
      }
      if ((((i_cloud_type(k) == ip_cloud_type_sw)) || ((i_cloud_type(k) == ip_cloud_type_si)))) {
        if (control.l_ls_cloud_extinction) {
          { const int _e153 = n_layer;
          for (i = n_cloud_top; i <= _e153; ++i) {
            { const int _e154 = n_cloud_profile(i);
            for (ll = 1; ll <= _e154; ++ll) {
              l = i_cloud_profile(ll, i);
              ls_cloud_extinction(l, i) = (ls_cloud_extinction(l, i) + (ss_prop.k_ext_tot_cloud_comp(l, i, k) * frac_cloud(l, i, i_cloud_type(k))));
            } }
          } }
        }
        if (control.l_ls_cloud_absorptivity) {
          { const int _e155 = n_layer;
          for (i = n_cloud_top; i <= _e155; ++i) {
            { const int _e156 = n_cloud_profile(i);
            for (ll = 1; ll <= _e156; ++ll) {
              l = i_cloud_profile(ll, i);
              ls_cloud_absorptivity(l, i) = (ls_cloud_absorptivity(l, i) + (((ss_prop.k_ext_tot_cloud_comp(l, i, k) - ss_prop.k_ext_scat_cloud_comp(l, i, k))) * frac_cloud(l, i, i_cloud_type(k))));
            } }
          } }
        }
      } else {
        if (control.l_cnv_cloud_extinction) {
          { const int _e157 = n_layer;
          for (i = n_cloud_top; i <= _e157; ++i) {
            { const int _e158 = n_cloud_profile(i);
            for (ll = 1; ll <= _e158; ++ll) {
              l = i_cloud_profile(ll, i);
              cnv_cloud_extinction(l, i) = (cnv_cloud_extinction(l, i) + (ss_prop.k_ext_tot_cloud_comp(l, i, k) * frac_cloud(l, i, i_cloud_type(k))));
            } }
          } }
        }
        if (control.l_cnv_cloud_absorptivity) {
          { const int _e159 = n_layer;
          for (i = n_cloud_top; i <= _e159; ++i) {
            { const int _e160 = n_cloud_profile(i);
            for (ll = 1; ll <= _e160; ++ll) {
              l = i_cloud_profile(ll, i);
              cnv_cloud_absorptivity(l, i) = (cnv_cloud_absorptivity(l, i) + (((ss_prop.k_ext_tot_cloud_comp(l, i, k) - ss_prop.k_ext_scat_cloud_comp(l, i, k))) * frac_cloud(l, i, i_cloud_type(k))));
            } }
          } }
        }
      }
    }
  } }
  { const int _e161 = (n_cloud_top - 1);
  for (i = 1; i <= _e161; ++i) {
    n_index = 0;
    { const int _e162 = n_profile;
    for (l = 1; l <= _e162; ++l) {
      if ((ss_prop.k_ext_scat_clr(l, i) > tiny_k)) {
        n_index = (n_index + 1);
        indx(n_index) = l;
      }
    } }
    if (control.l_rescale) {
      { const int _e163 = n_index;
      for (k = 1; k <= _e163; ++k) {
        tmp_inv(k) = (1.0 / ss_prop.k_ext_scat_clr(indx(k), i));
        ss_prop.forward_scatter_clr(indx(k), i) = (ss_prop.forward_scatter_clr(indx(k), i) * tmp_inv(k));
        { const int _e164 = n_order_phase;
        for (ls = 1; ls <= _e164; ++ls) {
          ss_prop.phase_fnc_clr(indx(k), i, ls) = (ss_prop.phase_fnc_clr(indx(k), i, ls) * tmp_inv(k));
        } }
      } }
      if ((control.i_direct_tau == ip_direct_csr_scaling)) {
        circumsolar_fraction(n_index, indx.p, control.half_angle, ss_prop.phase_fnc_clr.sec<1>(RG(ss_prop.phase_fnc_clr.lbound(1), ss_prop.phase_fnc_clr.ubound(1), 1), IX(i), IX(1)).p, ss_prop.forward_scatter_clr_csr.sec<1>(RG(ss_prop.forward_scatter_clr_csr.lbound(1), ss_prop.forward_scatter_clr_csr.ubound(1), 1), IX(i)).p, nd_profile);
      }
    } else {
      { const int _e165 = n_order_phase;
      for (ls = 1; ls <= _e165; ++ls) {
        { const int _e166 = n_index;
        for (k = 1; k <= _e166; ++k) {
          ss_prop.phase_fnc_clr(indx(k), i, ls) = (ss_prop.phase_fnc_clr(indx(k), i, ls) / ss_prop.k_ext_scat_clr(indx(k), i));
        } }
      } }
    }
    if (l_solar_phf) {
      { const int _e167 = n_index;
      for (k = 1; k <= _e167; ++k) {
        ss_prop.forward_solar_clr(indx(k), i) = (ss_prop.forward_solar_clr(indx(k), i) / ss_prop.k_ext_scat_clr(indx(k), i));
      } }
      { const int _e168 = n_direction;
      for (id = 1; id <= _e168; ++id) {
        { const int _e169 = n_index;
        for (k = 1; k <= _e169; ++k) {
          ss_prop.phase_fnc_solar_clr(indx(k), i, id) = (ss_prop.phase_fnc_solar_clr(indx(k), i, id) / ss_prop.k_ext_scat_clr(indx(k), i));
        } }
      } }
    }
  } }
  { const int _e170 = n_layer;
  for (i = n_cloud_top; i <= _e170; ++i) {
    n_index = 0;
    { const int _e171 = n_profile;
    for (l = 1; l <= _e171; ++l) {
      if ((ss_prop.k_ext_scat(l, i, 0) > tiny_k)) {
        n_index = (n_index + 1);
        indx(n_index) = l;
      }
    } }
    if (control.l_rescale) {
      { const int _e172 = n_index;
      for (k = 1; k <= _e172; ++k) {
        tmp_inv(k) = (1.0 / ss_prop.k_ext_scat(indx(k), i, 0));
        ss_prop.forward_scatter(indx(k), i, 0) = (ss_prop.forward_scatter(indx(k), i, 0) * tmp_inv(k));
        { const int _e173 = n_order_phase;
        for (ls = 1; ls <= _e173; ++ls) {
          ss_prop.phase_fnc(indx(k), i, ls, 0) = (ss_prop.phase_fnc(indx(k), i, ls, 0) * tmp_inv(k));
        } }
      } }
      if ((control.i_direct_tau == ip_direct_csr_scaling)) {
        circumsolar_fraction(n_index, indx.p, control.half_angle, ss_prop.phase_fnc.sec<1>(RG(ss_prop.phase_fnc.lbound(1), ss_prop.phase_fnc.ubound(1), 1), IX(i), IX(1), IX(0)).p, ss_prop.forward_scatter_csr.sec<1>(RG(ss_prop.forward_scatter_csr.lbound(1), ss_prop.forward_scatter_csr.ubound(1), 1), IX(i), IX(0)).p, nd_profile);
      }
    } else {
      { const int _e174 = n_order_phase;
      for (ls = 1; ls <= _e174; ++ls) {
        { const int _e175 = n_index;
        for (k = 1; k <= _e175; ++k) {
          ss_prop.phase_fnc(indx(k), i, ls, 0) = (ss_prop.phase_fnc(indx(k), i, ls, 0) / ss_prop.k_ext_scat(indx(k), i, 0));
        } }
      } }
    }
    if (l_solar_phf) {
      { const int _e176 = n_index;
      for (k = 1; k <= _e176; ++k) {
        ss_prop.forward_solar(indx(k), i, 0) = (ss_prop.forward_solar(indx(k), i, 0) / ss_prop.k_ext_scat(indx(k), i, 0));
      } }
      { const int _e177 = n_direction;
      for (id = 1; id <= _e177; ++id) {
        { const int _e178 = n_index;
        for (k = 1; k <= _e178; ++k) {
          ss_prop.phase_fnc_solar(indx(k), i, id, 0) = (ss_prop.phase_fnc_solar(indx(k), i, id, 0) / ss_prop.k_ext_scat(indx(k), i, 0));
        } }
      } }
    }
  } }
  if (((control.i_cloud != ip_cloud_mcica) || control.l_avg_phase_fnc)) {
    { const int _e179 = n_cloud_type;
    for (k = 1; k <= _e179; ++k) {
      { const int _e180 = n_layer;
      for (i = n_cloud_top; i <= _e180; ++i) {
        n_index = 0;
        { const int _e181 = n_profile;
        for (l = 1; l <= _e181; ++l) {
          if ((ss_prop.k_ext_scat(l, i, k) > tiny_k)) {
            n_index = (n_index + 1);
            indx(n_index) = l;
          }
        } }
        if (control.l_rescale) {
          { const int _e182 = n_index;
          for (j = 1; j <= _e182; ++j) {
            tmp_inv(j) = (1.0 / ss_prop.k_ext_scat(indx(j), i, k));
            ss_prop.forward_scatter(indx(j), i, k) = (ss_prop.forward_scatter(indx(j), i, k) * tmp_inv(j));
            { const int _e183 = n_order_phase;
            for (ls = 1; ls <= _e183; ++ls) {
              ss_prop.phase_fnc(indx(j), i, ls, k) = (ss_prop.phase_fnc(indx(j), i, ls, k) * tmp_inv(j));
            } }
          } }
        } else {
          { const int _e184 = n_order_phase;
          for (ls = 1; ls <= _e184; ++ls) {
            { const int _e185 = n_index;
            for (j = 1; j <= _e185; ++j) {
              ss_prop.phase_fnc(indx(j), i, ls, k) = (ss_prop.phase_fnc(indx(j), i, ls, k) / ss_prop.k_ext_scat(indx(j), i, k));
            } }
          } }
        }
        if (l_solar_phf) {
          { const int _e186 = n_index;
          for (j = 1; j <= _e186; ++j) {
            ss_prop.forward_solar(indx(j), i, k) = (ss_prop.forward_solar(indx(j), i, k) / ss_prop.k_ext_scat(indx(j), i, k));
          } }
          { const int _e187 = n_direction;
          for (id = 1; id <= _e187; ++id) {
            { const int _e188 = n_index;
            for (j = 1; j <= _e188; ++j) {
              ss_prop.phase_fnc_solar(indx(j), i, id, k) = (ss_prop.phase_fnc_solar(indx(j), i, id, k) / ss_prop.k_ext_scat(indx(j), i, k));
            } }
          } }
        }
        if ((control.l_rescale && (control.i_direct_tau == ip_direct_csr_scaling))) {
          circumsolar_fraction(n_index, indx.p, control.half_angle, ss_prop.phase_fnc.sec<1>(RG(ss_prop.phase_fnc.lbound(1), ss_prop.phase_fnc.ubound(1), 1), IX(i), IX(1), IX(k)).p, ss_prop.forward_scatter_csr.sec<1>(RG(ss_prop.forward_scatter_csr.lbound(1), ss_prop.forward_scatter_csr.ubound(1), 1), IX(i), IX(k)).p, nd_profile);
        }
      } }
    } }
  }
}

}  // namespace lfric::physics
