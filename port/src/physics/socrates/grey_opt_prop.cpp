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
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_out.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

// grey_opt_prop (grey_opt_prop.f90 lines 34-1554)
void grey_opt_prop(int& ierr, strctrl& control, strout& radout, int i_band, int n_profile, int n_layer, double* p_p, double* t_p, double* density_p, int n_order_phase, lg l_solar_phf, int n_direction, double* cos_sol_view_p, int i_rayleigh_scheme, int n_gas_rayleigh, int* index_rayleigh_p, double rayleigh_coeff_tot, double* rayleigh_coeff_gas_p, double* gas_mix_ratio_p, lg l_continuum, int n_continuum, double* k_continuum_p, double* amount_continuum_p, int n_aerosol_mr, double* aerosol_mix_ratio_p, int* aerosol_mr_source_p, int* aerosol_mr_type_index_p, int* i_aerosol_parametrization_p, int* i_humidity_pointer_p, double* humidities_p, double delta_humidity, double* mean_rel_humidity_p, double* aerosol_absorption_p, double* aerosol_scattering_p, double* aerosol_phase_fnc_p, int n_ukca_mode, double* ukca_modal_mixr_p, double* ukca_absorption_p, double* ukca_scattering_p, double* ukca_asymmetry_p, int* n_opt_level_aerosol_prsc_p, double* aerosol_pressure_prsc_p, double* aerosol_absorption_prsc_p, double* aerosol_scattering_prsc_p, double* aerosol_phase_fnc_prsc_p, int* n_cloud_profile_p, int* i_cloud_profile_p, int n_cloud_top, int n_condensed, lg* l_cloud_cmp_p, int* i_phase_cmp_p, int* i_condensed_param_p, double* condensed_param_list_p, double* condensed_mix_ratio_p, double* condensed_dim_char_p, double* condensed_rel_var_dens_p, int n_cloud_type, int* i_cloud_type_p, int n_opt_level_drop_prsc, double* drop_pressure_prsc_p, double* drop_absorption_prsc_p, double* drop_scattering_prsc_p, double* drop_phase_fnc_prsc_p, int n_opt_level_ice_prsc, double* ice_pressure_prsc_p, double* ice_absorption_prsc_p, double* ice_scattering_prsc_p, double* ice_phase_fnc_prsc_p, str_ss_prop& ss_prop, double* frac_cloud_p, double* cloud_extinction_p, double* cloud_absorptivity_p, double* ls_cloud_extinction_p, double* ls_cloud_absorptivity_p, double* cnv_cloud_extinction_p, double* cnv_cloud_absorptivity_p, int nd_profile, int nd_radiance_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_continuum, int nd_species, int nd_aerosol_species, int nd_aerosol_mixratio, int nd_humidities, int nd_cloud_parameter, int nd_cloud_component, int nd_cloud_type, int nd_phase_term, int nd_phf_term_aerosol_prsc, int nd_phf_term_cloud_prsc, int nd_max_order, int nd_direction, int nd_ukca_mode, int nd_profile_aerosol_prsc, int nd_profile_cloud_prsc, int nd_opt_level_aerosol_prsc, int nd_opt_level_cloud_prsc) {
  using rad_pcf::i_err_fatal;
  using rad_pcf::ip_rayleigh_total;
  using rad_pcf::ip_rayleigh_custom;
  using rad_pcf::ip_cloud_mcica;
  using rad_pcf::ip_direct_csr_scaling;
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
    throw std::runtime_error("grey_opt_prop: lines 457-478 not ported (not run in the reference cases)");
  }
  if (control.l_rayleigh) {
    { const auto _c1 = i_rayleigh_scheme;
    if (_c1 == ip_rayleigh_total) {
      {
        const auto _l9 = fview(rayleigh_coeff.sec<2>(RG(1, n_profile, 1), RG(1, n_layer, 1)));
        for (int _i3 = 1; _i3 <= _l9.ext[1]; ++_i3)
          for (int _i2 = 1; _i2 <= _l9.ext[0]; ++_i2)
            _l9.at(_i2, _i3) = rayleigh_coeff_tot;
      }
    }
    else if (_c1 == ip_rayleigh_custom) {
      throw std::runtime_error("grey_opt_prop: lines 500-506 not ported (not run in the reference cases)");
    }
    else {
      ierr = i_err_fatal;
      throw std::runtime_error("grey_opt_prop: error exit (ereport): " + ftrim(cmessage));
    }
    }
    if (control.l_rescale) {
      { const int _e10 = (n_cloud_top - 1);
      for (i = 1; i <= _e10; ++i) {
        { const int _e11 = n_profile;
        for (l = 1; l <= _e11; ++l) {
          ss_prop.k_grey_tot_clr(l, i) = 0.0;
          ss_prop.k_ext_scat_clr(l, i) = rayleigh_coeff(l, i);
          ss_prop.phase_fnc_clr(l, i, 1) = 0.0;
          ss_prop.forward_scatter_clr(l, i) = 0.0;
          ss_prop.forward_scatter_clr_csr(l, i) = 0.0;
        } }
      } }
      { const int _e12 = n_layer;
      for (i = n_cloud_top; i <= _e12; ++i) {
        { const int _e13 = n_profile;
        for (l = 1; l <= _e13; ++l) {
          throw std::runtime_error("grey_opt_prop: lines 532-536 not ported (not run in the reference cases)");
        } }
      } }
    } else {
      throw std::runtime_error("grey_opt_prop: lines 540-555 not ported (not run in the reference cases)");
    }
    if ((n_order_phase >= 2)) {
      throw std::runtime_error("grey_opt_prop: lines 560-581 not ported (not run in the reference cases)");
    }
    if (l_solar_phf) {
      throw std::runtime_error("grey_opt_prop: lines 589-606 not ported (not run in the reference cases)");
    }
  } else {
    if (control.l_rescale) {
      { const int _e14 = (n_cloud_top - 1);
      for (i = 1; i <= _e14; ++i) {
        { const int _e15 = n_profile;
        for (l = 1; l <= _e15; ++l) {
          ss_prop.k_grey_tot_clr(l, i) = 0.0;
          ss_prop.k_ext_scat_clr(l, i) = 0.0;
          ss_prop.phase_fnc_clr(l, i, 1) = 0.0;
          ss_prop.forward_scatter_clr(l, i) = 0.0;
          ss_prop.forward_scatter_clr_csr(l, i) = 0.0;
        } }
      } }
      { const int _e16 = n_layer;
      for (i = n_cloud_top; i <= _e16; ++i) {
        { const int _e17 = n_profile;
        for (l = 1; l <= _e17; ++l) {
          throw std::runtime_error("grey_opt_prop: lines 626-630 not ported (not run in the reference cases)");
        } }
      } }
    } else {
      throw std::runtime_error("grey_opt_prop: lines 634-649 not ported (not run in the reference cases)");
    }
    { const int _e18 = n_order_phase;
    for (ls = 2; ls <= _e18; ++ls) {
      { const int _e19 = (n_cloud_top - 1);
      for (i = 1; i <= _e19; ++i) {
        throw std::runtime_error("grey_opt_prop: lines 653-655 not ported (not run in the reference cases)");
      } }
      { const int _e20 = n_layer;
      for (i = n_cloud_top; i <= _e20; ++i) {
        throw std::runtime_error("grey_opt_prop: lines 658-660 not ported (not run in the reference cases)");
      } }
    } }
  }
  if (control.l_aerosol) {
    opt_prop_aerosol(ierr, n_profile, 1, (n_cloud_top - 1), n_order_phase, control.l_rescale, control.n_order_forward, control.l_henyey_greenstein_pf, n_aerosol_mr, aerosol_mix_ratio.p, aerosol_mr_source.p, aerosol_mr_type_index.p, i_aerosol_parametrization.p, i_humidity_pointer.p, humidities.p, delta_humidity, mean_rel_humidity.p, aerosol_absorption.p, aerosol_scattering.p, aerosol_phase_fnc.p, l_solar_phf, control.n_order_phase_solar, n_direction, cos_sol_view.p, p.p, density.p, n_opt_level_aerosol_prsc.p, aerosol_pressure_prsc.p, aerosol_absorption_prsc.p, aerosol_scattering_prsc.p, aerosol_phase_fnc_prsc.p, ss_prop.k_grey_tot_clr.p, ss_prop.k_ext_scat_clr.p, ss_prop.phase_fnc_clr.p, ss_prop.forward_scatter_clr.p, ss_prop.forward_solar_clr.p, ss_prop.phase_fnc_solar_clr.p, nd_profile, nd_radiance_profile, nd_layer, 1, nd_layer_clr, nd_aerosol_species, nd_aerosol_mixratio, nd_humidities, nd_phase_term, nd_max_order, nd_direction, nd_profile_aerosol_prsc, nd_opt_level_aerosol_prsc, nd_phf_term_aerosol_prsc);
    opt_prop_aerosol(ierr, n_profile, n_cloud_top, n_layer, n_order_phase, control.l_rescale, control.n_order_forward, control.l_henyey_greenstein_pf, n_aerosol_mr, aerosol_mix_ratio.p, aerosol_mr_source.p, aerosol_mr_type_index.p, i_aerosol_parametrization.p, i_humidity_pointer.p, humidities.p, delta_humidity, mean_rel_humidity.p, aerosol_absorption.p, aerosol_scattering.p, aerosol_phase_fnc.p, l_solar_phf, control.n_order_phase_solar, n_direction, cos_sol_view.p, p.p, density.p, n_opt_level_aerosol_prsc.p, aerosol_pressure_prsc.p, aerosol_absorption_prsc.p, aerosol_scattering_prsc.p, aerosol_phase_fnc_prsc.p, ss_prop.k_grey_tot.sec<2>(RG(ss_prop.k_grey_tot.lbound(1), ss_prop.k_grey_tot.ubound(1), 1), RG(ss_prop.k_grey_tot.lbound(2), ss_prop.k_grey_tot.ubound(2), 1), IX(0)).p, ss_prop.k_ext_scat.sec<2>(RG(ss_prop.k_ext_scat.lbound(1), ss_prop.k_ext_scat.ubound(1), 1), RG(ss_prop.k_ext_scat.lbound(2), ss_prop.k_ext_scat.ubound(2), 1), IX(0)).p, ss_prop.phase_fnc.sec<3>(RG(ss_prop.phase_fnc.lbound(1), ss_prop.phase_fnc.ubound(1), 1), RG(ss_prop.phase_fnc.lbound(2), ss_prop.phase_fnc.ubound(2), 1), RG(ss_prop.phase_fnc.lbound(3), ss_prop.phase_fnc.ubound(3), 1), IX(0)).p, ss_prop.forward_scatter.sec<2>(RG(ss_prop.forward_scatter.lbound(1), ss_prop.forward_scatter.ubound(1), 1), RG(ss_prop.forward_scatter.lbound(2), ss_prop.forward_scatter.ubound(2), 1), IX(0)).p, ss_prop.forward_solar.sec<2>(RG(ss_prop.forward_solar.lbound(1), ss_prop.forward_solar.ubound(1), 1), RG(ss_prop.forward_solar.lbound(2), ss_prop.forward_solar.ubound(2), 1), IX(0)).p, ss_prop.phase_fnc_solar.sec<3>(RG(ss_prop.phase_fnc_solar.lbound(1), ss_prop.phase_fnc_solar.ubound(1), 1), RG(ss_prop.phase_fnc_solar.lbound(2), ss_prop.phase_fnc_solar.ubound(2), 1), RG(ss_prop.phase_fnc_solar.lbound(3), ss_prop.phase_fnc_solar.ubound(3), 1), IX(0)).p, nd_profile, nd_radiance_profile, nd_layer, id_ct, nd_layer, nd_aerosol_species, nd_aerosol_mixratio, nd_humidities, nd_phase_term, nd_max_order, nd_direction, nd_profile_aerosol_prsc, nd_opt_level_aerosol_prsc, nd_phf_term_aerosol_prsc);
  }
  if (control.l_aerosol_mode) {
    throw std::runtime_error("grey_opt_prop: lines 730-752 not ported (not run in the reference cases)");
  }
  if (control.l_aerosol_absorption_band) {
    throw std::runtime_error("grey_opt_prop: lines 757-769 not ported (not run in the reference cases)");
  }
  if (control.l_aerosol_scattering_band) {
    throw std::runtime_error("grey_opt_prop: lines 772-793 not ported (not run in the reference cases)");
  }
  if (control.l_aerosol_asymmetry_band) {
    throw std::runtime_error("grey_opt_prop: lines 798-809 not ported (not run in the reference cases)");
  }
  if (l_continuum) {
    { const int _e21 = n_continuum;
    for (j = 1; j <= _e21; ++j) {
      { const int _e22 = (n_cloud_top - 1);
      for (i = 1; i <= _e22; ++i) {
        { const int _e23 = n_profile;
        for (l = 1; l <= _e23; ++l) {
          ss_prop.k_grey_tot_clr(l, i) = (ss_prop.k_grey_tot_clr(l, i) + (k_continuum(j) * amount_continuum(l, i, j)));
        } }
      } }
      { const int _e24 = n_layer;
      for (i = n_cloud_top; i <= _e24; ++i) {
        { const int _e25 = n_profile;
        for (l = 1; l <= _e25; ++l) {
          throw std::runtime_error("grey_opt_prop: lines 823-824 not ported (not run in the reference cases)");
        } }
      } }
    } }
  }
  { const int _e26 = (n_cloud_top - 1);
  for (i = 1; i <= _e26; ++i) {
    { const int _e27 = n_profile;
    for (l = 1; l <= _e27; ++l) {
      ss_prop.k_grey_tot_clr(l, i) = (ss_prop.k_grey_tot_clr(l, i) + ss_prop.k_ext_scat_clr(l, i));
    } }
  } }
  { const int _e28 = n_layer;
  for (i = n_cloud_top; i <= _e28; ++i) {
    { const int _e29 = n_profile;
    for (l = 1; l <= _e29; ++l) {
      throw std::runtime_error("grey_opt_prop: lines 843-844 not ported (not run in the reference cases)");
    } }
  } }
  if ((!control.l_cloud)) {
    if (control.l_rescale) {
      { const int _e30 = (n_cloud_top - 1);
      for (i = 1; i <= _e30; ++i) {
        n_index = 0;
        { const int _e31 = n_profile;
        for (l = 1; l <= _e31; ++l) {
          if ((ss_prop.k_ext_scat_clr(l, i) > tiny_k)) {
            n_index = (n_index + 1);
            indx(n_index) = l;
          }
        } }
        { const int _e32 = n_index;
        for (l = 1; l <= _e32; ++l) {
          tmp_inv(l) = (1.0 / ss_prop.k_ext_scat_clr(indx(l), i));
          ss_prop.forward_scatter_clr(indx(l), i) = (ss_prop.forward_scatter_clr(indx(l), i) * tmp_inv(l));
          { const int _e33 = n_order_phase;
          for (ls = 1; ls <= _e33; ++ls) {
            ss_prop.phase_fnc_clr(indx(l), i, ls) = (ss_prop.phase_fnc_clr(indx(l), i, ls) * tmp_inv(l));
          } }
        } }
        if ((control.i_direct_tau == ip_direct_csr_scaling)) {
          throw std::runtime_error("grey_opt_prop: lines 878-883 not ported (not run in the reference cases)");
        }
      } }
      { const int _e34 = n_layer;
      for (i = n_cloud_top; i <= _e34; ++i) {
        n_index = 0;
        { const int _e35 = n_profile;
        for (l = 1; l <= _e35; ++l) {
          throw std::runtime_error("grey_opt_prop: lines 889-892 not ported (not run in the reference cases)");
        } }
        { const int _e36 = n_index;
        for (l = 1; l <= _e36; ++l) {
          throw std::runtime_error("grey_opt_prop: lines 895-901 not ported (not run in the reference cases)");
        } }
        if ((control.i_direct_tau == ip_direct_csr_scaling)) {
          throw std::runtime_error("grey_opt_prop: lines 905-910 not ported (not run in the reference cases)");
        }
      } }
    } else {
      throw std::runtime_error("grey_opt_prop: lines 914-933 not ported (not run in the reference cases)");
    }
    if (l_solar_phf) {
      throw std::runtime_error("grey_opt_prop: lines 938-976 not ported (not run in the reference cases)");
    }
    return;
  }
  { const int _e37 = n_cloud_type;
  for (k = 1; k <= _e37; ++k) {
    throw std::runtime_error("grey_opt_prop: lines 995-1027 not ported (not run in the reference cases)");
  } }
  if (((control.i_cloud == ip_cloud_mcica) && (!control.l_avg_phase_fnc))) {
    throw std::runtime_error("grey_opt_prop: lines 1035-1051 not ported (not run in the reference cases)");
  }
  if (control.l_cloud_extinction) {
    throw std::runtime_error("grey_opt_prop: lines 1057-1061 not ported (not run in the reference cases)");
  }
  if (control.l_cloud_absorptivity) {
    throw std::runtime_error("grey_opt_prop: lines 1065-1069 not ported (not run in the reference cases)");
  }
  if (control.l_ls_cloud_extinction) {
    throw std::runtime_error("grey_opt_prop: lines 1073-1077 not ported (not run in the reference cases)");
  }
  if (control.l_ls_cloud_absorptivity) {
    throw std::runtime_error("grey_opt_prop: lines 1081-1085 not ported (not run in the reference cases)");
  }
  if (control.l_cnv_cloud_extinction) {
    throw std::runtime_error("grey_opt_prop: lines 1089-1093 not ported (not run in the reference cases)");
  }
  if (control.l_cnv_cloud_absorptivity) {
    throw std::runtime_error("grey_opt_prop: lines 1097-1101 not ported (not run in the reference cases)");
  }
  { const int _e38 = n_condensed;
  for (k = 1; k <= _e38; ++k) {
    throw std::runtime_error("grey_opt_prop: lines 1120-1362 not ported (not run in the reference cases)");
  } }
  { const int _e39 = (n_cloud_top - 1);
  for (i = 1; i <= _e39; ++i) {
    throw std::runtime_error("grey_opt_prop: lines 1375-1426 not ported (not run in the reference cases)");
  } }
  { const int _e40 = n_layer;
  for (i = n_cloud_top; i <= _e40; ++i) {
    throw std::runtime_error("grey_opt_prop: lines 1432-1483 not ported (not run in the reference cases)");
  } }
  if (((control.i_cloud != ip_cloud_mcica) || control.l_avg_phase_fnc)) {
    throw std::runtime_error("grey_opt_prop: lines 1490-1547 not ported (not run in the reference cases)");
  }
}

}  // namespace lfric::physics
