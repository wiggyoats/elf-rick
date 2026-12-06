// opt_prop_ice_cloud (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/opt_prop_ice_cloud.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/opt_prop_pade_2_mod.hpp"
#include "physics/socrates/opt_prop_fu_phf_mod.hpp"
#include "physics/socrates/opt_prop_baran_mod.hpp"
#include "physics/socrates/prsc_opt_prop.hpp"

namespace lfric::physics {

// opt_prop_ice_cloud (opt_prop_ice_cloud.f90 lines 33-963)
void opt_prop_ice_cloud(int& ierr, int n_profile, int n_layer, int n_cloud_top, int* n_cloud_profile_p, int* i_cloud_profile_p, int n_order_phase, lg l_rescale, int n_order_forward, lg l_henyey_greenstein_pf, lg l_solar_phf, lg l_lanczos, int n_order_phase_solar, int n_direction, double* cos_sol_view_p, int i_parametrization_ice, double* ice_cloud_parameter_p, double* ice_mass_frac_p, double* dim_char_ice_p, double* p_p, double* t_p, double* density_p, int n_opt_level_cloud_prsc, double* ice_pressure_prsc_p, double* ice_absorption_prsc_p, double* ice_scattering_prsc_p, double* ice_phase_fnc_prsc_p, double* k_ext_tot_cloud_p, double* k_ext_scat_cloud_p, double* phase_fnc_cloud_p, double* forward_scatter_cloud_p, double* forward_solar_cloud_p, double* phase_fnc_solar_cloud_p, int nd_profile, int nd_radiance_profile, int nd_layer, int id_ct, int nd_direction, int nd_phase_term, int nd_max_order, int nd_cloud_parameter, int nd_profile_prsc, int nd_opt_level_prsc) {
  using rad_pcf::i_err_fatal;
  using rad_pcf::ip_ice_fu_phf;
  using rad_pcf::ip_ice_baran;
  using rad_pcf::ip_sun_shine_vn2_ir;
  using rad_pcf::ip_slingo_schrecker_ice;
  using rad_pcf::ip_slingo_schr_ice_phf;
  using rad_pcf::ip_ice_unparametrized;
  using rad_pcf::ip_ice_t_iwc;
  using rad_pcf::ip_ice_iwc_only;
  using rad_pcf::ip_ice_fu_solar;
  using rad_pcf::ip_ice_fu_ir;
  using rad_pcf::ip_ice_adt_10;
  using rad_pcf::ip_ice_adt;
  using rad_pcf::ip_sun_shine_vn2_vis;
  using rad_pcf::ip_ice_pade_2_phf;
  using rad_ccf::pi;
  using errormessagelength_mod::errormessagelength;
  Fa<int, 1> n_cloud_profile(n_cloud_profile_p, id_ct, nd_layer);
  Fa<int, 2> i_cloud_profile(i_cloud_profile_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> cos_sol_view(cos_sol_view_p, 1, nd_radiance_profile, 1, nd_direction);
  Fa<double, 1> ice_cloud_parameter(ice_cloud_parameter_p, 1, nd_cloud_parameter);
  Fa<double, 2> ice_mass_frac(ice_mass_frac_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> dim_char_ice(dim_char_ice_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> p(p_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> t(t_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> density(density_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> ice_pressure_prsc(ice_pressure_prsc_p, 1, nd_profile_prsc, 1, nd_opt_level_prsc);
  Fa<double, 2> ice_absorption_prsc(ice_absorption_prsc_p, 1, nd_profile_prsc, 1, nd_opt_level_prsc);
  Fa<double, 2> ice_scattering_prsc(ice_scattering_prsc_p, 1, nd_profile_prsc, 1, nd_opt_level_prsc);
  Fa<double, 3> ice_phase_fnc_prsc(ice_phase_fnc_prsc_p, 1, nd_profile_prsc, 1, nd_opt_level_prsc, 1, nd_phase_term);
  Fa<double, 2> k_ext_tot_cloud(k_ext_tot_cloud_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> k_ext_scat_cloud(k_ext_scat_cloud_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 3> phase_fnc_cloud(phase_fnc_cloud_p, 1, nd_profile, id_ct, nd_layer, 1, nd_max_order);
  Fa<double, 2> forward_scatter_cloud(forward_scatter_cloud_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> forward_solar_cloud(forward_solar_cloud_p, 1, nd_radiance_profile, id_ct, nd_layer);
  Fa<double, 3> phase_fnc_solar_cloud(phase_fnc_solar_cloud_p, 1, nd_radiance_profile, id_ct, nd_layer, 1, nd_direction);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "OPT_PROP_ICE_CLOUD";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int id = uninit_value<int>();
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> asymmetry_process; asymmetry_process.allocate(1, nd_profile, id_ct, nd_layer);
  [[maybe_unused]] double omega = uninit_value<double>();
  [[maybe_unused]] double x = uninit_value<double>();
  [[maybe_unused]] double y = uninit_value<double>();
  [[maybe_unused]] double t_celsius = uninit_value<double>();
  [[maybe_unused]] double temp_correction = uninit_value<double>();
  [[maybe_unused]] double phf_tmp = uninit_value<double>();
  [[maybe_unused]] double smoothing = uninit_value<double>();
  [[maybe_unused]] double cnst1 = uninit_value<double>();
  [[maybe_unused]] Fal<double, 1> p_legendre_ls; p_legendre_ls.allocate(1, nd_radiance_profile);
  [[maybe_unused]] Fal<double, 1> p_legendre_ls_m1; p_legendre_ls_m1.allocate(1, nd_radiance_profile);
  [[maybe_unused]] Fal<double, 1> p_legendre_tmp; p_legendre_tmp.allocate(1, nd_radiance_profile);
  [[maybe_unused]] Fal<double, 1> ks_phf; ks_phf.allocate(1, nd_radiance_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  if ((((((n_order_phase == 1)) && ((i_parametrization_ice == ip_ice_pade_2_phf))) && l_rescale) && ((n_order_forward == 2)))) {
    opt_prop_pade_2(id_ct, n_cloud_top, n_layer, n_cloud_profile, i_cloud_profile, ice_cloud_parameter, ice_mass_frac, dim_char_ice, k_ext_tot_cloud, k_ext_scat_cloud, asymmetry_process, phase_fnc_cloud, forward_scatter_cloud);
  } else if ((((((n_order_phase == 1)) && ((i_parametrization_ice == ip_ice_fu_phf))) && l_rescale) && ((n_order_forward == 2)))) {
    opt_prop_fu_phf(id_ct, n_cloud_top, n_layer, n_cloud_profile, i_cloud_profile, ice_cloud_parameter, ice_mass_frac, dim_char_ice, k_ext_tot_cloud, k_ext_scat_cloud, asymmetry_process, phase_fnc_cloud, forward_scatter_cloud);
  } else if ((((((n_order_phase == 1)) && ((i_parametrization_ice == ip_ice_baran))) && l_rescale) && ((n_order_forward == 2)))) {
    opt_prop_baran(id_ct, n_cloud_top, n_layer, n_cloud_profile, i_cloud_profile, ice_cloud_parameter, ice_mass_frac, dim_char_ice, t, k_ext_tot_cloud, k_ext_scat_cloud, asymmetry_process, phase_fnc_cloud, forward_scatter_cloud);
  } else if (((((((((((((((i_parametrization_ice == ip_slingo_schrecker_ice)) || ((i_parametrization_ice == ip_ice_adt))) || ((i_parametrization_ice == ip_ice_adt_10))) || ((i_parametrization_ice == ip_ice_fu_solar))) || ((i_parametrization_ice == ip_ice_fu_ir))) || ((i_parametrization_ice == ip_sun_shine_vn2_ir))) || ((i_parametrization_ice == ip_sun_shine_vn2_ir))) || ((i_parametrization_ice == ip_ice_t_iwc))) || ((i_parametrization_ice == ip_ice_iwc_only))) || ((i_parametrization_ice == ip_ice_baran))) || ((l_henyey_greenstein_pf && ((i_parametrization_ice == ip_ice_pade_2_phf))))) || ((l_henyey_greenstein_pf && ((i_parametrization_ice == ip_slingo_schr_ice_phf))))) || ((l_henyey_greenstein_pf && ((i_parametrization_ice == ip_ice_fu_phf)))))) {
    { const auto _c1 = i_parametrization_ice;
    if (_c1 == ip_slingo_schrecker_ice || _c1 == ip_slingo_schr_ice_phf) {
      { const int _e2 = n_layer;
      for (i = n_cloud_top; i <= _e2; ++i) {
        { const int _e3 = n_cloud_profile(i);
        for (ll = 1; ll <= _e3; ++ll) {
          l = i_cloud_profile(ll, i);
          k_ext_tot_cloud(l, i) = (ice_mass_frac(l, i) * ((ice_cloud_parameter(1) + (ice_cloud_parameter(2) / dim_char_ice(l, i)))));
          k_ext_scat_cloud(l, i) = (k_ext_tot_cloud(l, i) * (((1.0 - ice_cloud_parameter(3)) - (ice_cloud_parameter(4) * dim_char_ice(l, i)))));
          asymmetry_process(l, i) = (ice_cloud_parameter(5) + (ice_cloud_parameter(6) * dim_char_ice(l, i)));
          phase_fnc_cloud(l, i, 1) = (k_ext_scat_cloud(l, i) * asymmetry_process(l, i));
        } }
      } }
    }
    else if (_c1 == ip_ice_adt) {
      { const int _e4 = n_layer;
      for (i = n_cloud_top; i <= _e4; ++i) {
        { const int _e5 = n_cloud_profile(i);
        for (ll = 1; ll <= _e5; ++ll) {
          l = i_cloud_profile(ll, i);
          x = std::log((dim_char_ice(l, i) / ice_cloud_parameter(10)));
          if ((x > 0.0)) {
            k_ext_tot_cloud(l, i) = (ice_mass_frac(l, i) * std::exp((ice_cloud_parameter(1) + (x * ((ice_cloud_parameter(2) + (x * ((ice_cloud_parameter(3) + (x * ((ice_cloud_parameter(4) + (x * ice_cloud_parameter(5))))))))))))));
          } else if ((x <= 0.0)) {
            k_ext_tot_cloud(l, i) = (ice_mass_frac(l, i) * std::exp((ice_cloud_parameter(1) + (x * ((ice_cloud_parameter(6) + (x * ((ice_cloud_parameter(7) + (x * ((ice_cloud_parameter(8) + (x * ice_cloud_parameter(9))))))))))))));
          }
          x = std::log((dim_char_ice(l, i) / ice_cloud_parameter(20)));
          if ((x > 0.0)) {
            k_ext_scat_cloud(l, i) = (k_ext_tot_cloud(l, i) * ((1.0 - ((ice_cloud_parameter(11) + (x * ((ice_cloud_parameter(12) + (x * ((ice_cloud_parameter(13) + (x * ((ice_cloud_parameter(14) + (x * ice_cloud_parameter(15))))))))))))))));
          } else if ((x <= 0.0)) {
            k_ext_scat_cloud(l, i) = (k_ext_tot_cloud(l, i) * ((1.0 - ((ice_cloud_parameter(11) + (x * ((ice_cloud_parameter(16) + (x * ((ice_cloud_parameter(17) + (x * ((ice_cloud_parameter(18) + (x * ice_cloud_parameter(19))))))))))))))));
          }
          x = std::log((dim_char_ice(l, i) / ice_cloud_parameter(30)));
          if ((x > 0.0)) {
            asymmetry_process(l, i) = (ice_cloud_parameter(21) + (x * ((ice_cloud_parameter(22) + (x * ((ice_cloud_parameter(23) + (x * ((ice_cloud_parameter(24) + (x * ice_cloud_parameter(25))))))))))));
          } else if ((x <= 0.0)) {
            asymmetry_process(l, i) = (ice_cloud_parameter(21) + (x * ((ice_cloud_parameter(26) + (x * ((ice_cloud_parameter(27) + (x * ((ice_cloud_parameter(28) + (x * ice_cloud_parameter(29))))))))))));
          }
          phase_fnc_cloud(l, i, 1) = (k_ext_scat_cloud(l, i) * asymmetry_process(l, i));
        } }
      } }
    }
    else if (_c1 == ip_ice_adt_10) {
      { const int _e6 = n_layer;
      for (i = n_cloud_top; i <= _e6; ++i) {
        { const int _e7 = n_cloud_profile(i);
        for (ll = 1; ll <= _e7; ++ll) {
          l = i_cloud_profile(ll, i);
          x = (dim_char_ice(l, i) / ice_cloud_parameter(12));
          y = (ice_cloud_parameter(6) + (x * ((ice_cloud_parameter(7) + (x * ((ice_cloud_parameter(8) + (x * ((ice_cloud_parameter(9) + (x * ((ice_cloud_parameter(10) + (x * ice_cloud_parameter(11)))))))))))))));
          k_ext_tot_cloud(l, i) = (ice_mass_frac(l, i) * std::exp((ice_cloud_parameter(1) + (x * ((ice_cloud_parameter(2) + (x * ((ice_cloud_parameter(3) + (x * ((ice_cloud_parameter(4) + (x * ((ice_cloud_parameter(5) + (x * y))))))))))))))));
          x = (dim_char_ice(l, i) / ice_cloud_parameter(24));
          y = (ice_cloud_parameter(18) + (x * ((ice_cloud_parameter(19) + (x * ((ice_cloud_parameter(20) + (x * ((ice_cloud_parameter(21) + (x * ((ice_cloud_parameter(22) + (x * ice_cloud_parameter(23)))))))))))))));
          k_ext_scat_cloud(l, i) = (k_ext_tot_cloud(l, i) * ((1.0 - ((ice_cloud_parameter(13) + (x * ((ice_cloud_parameter(14) + (x * ((ice_cloud_parameter(15) + (x * ((ice_cloud_parameter(16) + (x * ((ice_cloud_parameter(17) + (x * y))))))))))))))))));
          x = (dim_char_ice(l, i) / ice_cloud_parameter(36));
          y = (ice_cloud_parameter(30) + (x * ((ice_cloud_parameter(31) + (x * ((ice_cloud_parameter(32) + (x * ((ice_cloud_parameter(33) + (x * ((ice_cloud_parameter(34) + (x * ice_cloud_parameter(35)))))))))))))));
          asymmetry_process(l, i) = (ice_cloud_parameter(25) + (x * ((ice_cloud_parameter(26) + (x * ((ice_cloud_parameter(27) + (x * ((ice_cloud_parameter(28) + (x * ((ice_cloud_parameter(29) + (x * y))))))))))))));
          phase_fnc_cloud(l, i, 1) = (k_ext_scat_cloud(l, i) * asymmetry_process(l, i));
        } }
      } }
    }
    else if (_c1 == ip_sun_shine_vn2_vis) {
      { const int _e8 = n_layer;
      for (i = n_cloud_top; i <= _e8; ++i) {
        { const int _e9 = n_cloud_profile(i);
        for (ll = 1; ll <= _e9; ++ll) {
          l = i_cloud_profile(ll, i);
          t_celsius = (t(l, i) - 2.7316e+02);
          temp_correction = (1.047 + (t_celsius * (((-9.13e-05) + (t_celsius * ((2.026e-04 - (1.056e-05 * t_celsius))))))));
          k_ext_tot_cloud(l, i) = ((temp_correction * ice_mass_frac(l, i)) / ((3.05548e-02 + ((2.54802e+02 * density(l, i)) * ice_mass_frac(l, i)))));
          k_ext_scat_cloud(l, i) = ((k_ext_tot_cloud(l, i) * ((1.0 - (ice_cloud_parameter(1) * std::exp((ice_cloud_parameter(2) * std::log(((density(l, i) * ice_mass_frac(l, i)) + 1.0e-12)))))))) * ((1.0 + ((ice_cloud_parameter(5) * ((temp_correction - 1.0))) / temp_correction))));
          asymmetry_process(l, i) = ((ice_cloud_parameter(3) * std::exp((ice_cloud_parameter(4) * std::log(((density(l, i) * ice_mass_frac(l, i)) + 1.0e-12))))) * ((1.0 + ((ice_cloud_parameter(6) * ((temp_correction - 1.0))) / temp_correction))));
          phase_fnc_cloud(l, i, 1) = (k_ext_scat_cloud(l, i) * asymmetry_process(l, i));
        } }
      } }
    }
    else if (_c1 == ip_sun_shine_vn2_ir) {
      { const int _e10 = n_layer;
      for (i = n_cloud_top; i <= _e10; ++i) {
        { const int _e11 = n_cloud_profile(i);
        for (ll = 1; ll <= _e11; ++ll) {
          l = i_cloud_profile(ll, i);
          t_celsius = (t(l, i) - 2.7316e+02);
          temp_correction = (1.047 + (t_celsius * (((-9.13e-05) + (t_celsius * ((2.026e-04 - (1.056e-05 * t_celsius))))))));
          k_ext_tot_cloud(l, i) = ((temp_correction * ice_mass_frac(l, i)) / ((6.30689e-02 + ((2.65874e+02 * density(l, i)) * ice_mass_frac(l, i)))));
        } }
      } }
    }
    else if (_c1 == ip_ice_fu_solar) {
      { const int _e12 = n_layer;
      for (i = n_cloud_top; i <= _e12; ++i) {
        { const int _e13 = n_cloud_profile(i);
        for (ll = 1; ll <= _e13; ++ll) {
          l = i_cloud_profile(ll, i);
          k_ext_tot_cloud(l, i) = (ice_mass_frac(l, i) * ((ice_cloud_parameter(1) + (ice_cloud_parameter(2) / dim_char_ice(l, i)))));
          omega = (1.0 - ((ice_cloud_parameter(3) + (dim_char_ice(l, i) * ((ice_cloud_parameter(4) + (dim_char_ice(l, i) * ((ice_cloud_parameter(5) + (dim_char_ice(l, i) * ice_cloud_parameter(6)))))))))));
          k_ext_scat_cloud(l, i) = (k_ext_tot_cloud(l, i) * omega);
          asymmetry_process(l, i) = (ice_cloud_parameter(7) + (dim_char_ice(l, i) * ((ice_cloud_parameter(8) + (dim_char_ice(l, i) * ((ice_cloud_parameter(9) + (dim_char_ice(l, i) * (ice_cloud_parameter(10))))))))));
          phase_fnc_cloud(l, i, 1) = (k_ext_scat_cloud(l, i) * asymmetry_process(l, i));
          forward_scatter_cloud(l, i) = (k_ext_scat_cloud(l, i) * ((((1.0 / fmax2(1.0, (2.0 * omega))) + ice_cloud_parameter(11)) + (dim_char_ice(l, i) * ((ice_cloud_parameter(12) + (dim_char_ice(l, i) * ((ice_cloud_parameter(13) + (dim_char_ice(l, i) * (ice_cloud_parameter(14))))))))))));
        } }
      } }
    }
    else if (_c1 == ip_ice_fu_ir) {
      { const int _e14 = n_layer;
      for (i = n_cloud_top; i <= _e14; ++i) {
        { const int _e15 = n_cloud_profile(i);
        for (ll = 1; ll <= _e15; ++ll) {
          l = i_cloud_profile(ll, i);
          k_ext_tot_cloud(l, i) = (ice_mass_frac(l, i) * ((((((ice_cloud_parameter(3) / dim_char_ice(l, i)) + ice_cloud_parameter(2))) / dim_char_ice(l, i)) + ice_cloud_parameter(1))));
          k_ext_scat_cloud(l, i) = (k_ext_tot_cloud(l, i) - (((ice_mass_frac(l, i) / dim_char_ice(l, i))) * ((ice_cloud_parameter(4) + (dim_char_ice(l, i) * ((ice_cloud_parameter(5) + (dim_char_ice(l, i) * ((ice_cloud_parameter(6) + (dim_char_ice(l, i) * ice_cloud_parameter(7))))))))))));
          asymmetry_process(l, i) = (ice_cloud_parameter(8) + (dim_char_ice(l, i) * ((ice_cloud_parameter(9) + (dim_char_ice(l, i) * ((ice_cloud_parameter(10) + (dim_char_ice(l, i) * (ice_cloud_parameter(11))))))))));
          phase_fnc_cloud(l, i, 1) = (k_ext_scat_cloud(l, i) * asymmetry_process(l, i));
        } }
      } }
    }
    else if (_c1 == ip_ice_fu_phf) {
      opt_prop_fu_phf(id_ct, n_cloud_top, n_layer, n_cloud_profile, i_cloud_profile, ice_cloud_parameter, ice_mass_frac, dim_char_ice, k_ext_tot_cloud, k_ext_scat_cloud, asymmetry_process, phase_fnc_cloud, Fa<double, 2>());
    }
    else if (_c1 == ip_ice_t_iwc) {
      { const int _e16 = n_layer;
      for (i = n_cloud_top; i <= _e16; ++i) {
        { const int _e17 = n_cloud_profile(i);
        for (ll = 1; ll <= _e17; ++ll) {
          l = i_cloud_profile(ll, i);
          x = std::log(fmin2((ice_mass_frac(l, i) + 1.0e-12), 1.0e-01));
          k_ext_tot_cloud(l, i) = std::exp(((ice_cloud_parameter(1) + (ice_cloud_parameter(2) * t(l, i))) + (ice_cloud_parameter(3) * x)));
          k_ext_scat_cloud(l, i) = (k_ext_tot_cloud(l, i) * fmin2(((ice_cloud_parameter(4) + (ice_cloud_parameter(5) * t(l, i))) + (ice_cloud_parameter(6) * x)), 1.0));
          asymmetry_process(l, i) = fmin2(((ice_cloud_parameter(7) + (ice_cloud_parameter(8) * t(l, i))) + (ice_cloud_parameter(9) * x)), (1.0 - std::numeric_limits<double>::epsilon()));
          phase_fnc_cloud(l, i, 1) = (k_ext_scat_cloud(l, i) * asymmetry_process(l, i));
        } }
      } }
    }
    else if (_c1 == ip_ice_iwc_only) {
      { const int _e18 = n_layer;
      for (i = n_cloud_top; i <= _e18; ++i) {
        { const int _e19 = n_cloud_profile(i);
        for (ll = 1; ll <= _e19; ++ll) {
          l = i_cloud_profile(ll, i);
          x = fmin2((ice_mass_frac(l, i) + 1.0e-12), 1.0e-01);
          k_ext_tot_cloud(l, i) = (ice_cloud_parameter(1) * x);
          k_ext_scat_cloud(l, i) = (ice_cloud_parameter(2) * x);
          asymmetry_process(l, i) = fmin2((ice_cloud_parameter(3) * std::exp((ice_cloud_parameter(4) * std::log(x)))), (1.0 - std::numeric_limits<double>::epsilon()));
          phase_fnc_cloud(l, i, 1) = (k_ext_scat_cloud(l, i) * asymmetry_process(l, i));
        } }
      } }
    }
    else if (_c1 == ip_ice_baran) {
      opt_prop_baran(id_ct, n_cloud_top, n_layer, n_cloud_profile, i_cloud_profile, ice_cloud_parameter, ice_mass_frac, dim_char_ice, t, k_ext_tot_cloud, k_ext_scat_cloud, asymmetry_process, phase_fnc_cloud, Fa<double, 2>());
    }
    else if (_c1 == ip_ice_pade_2_phf) {
      opt_prop_pade_2(id_ct, n_cloud_top, n_layer, n_cloud_profile, i_cloud_profile, ice_cloud_parameter, ice_mass_frac, dim_char_ice, k_ext_tot_cloud, k_ext_scat_cloud, asymmetry_process, phase_fnc_cloud, Fa<double, 2>());
    }
    }
    { const int _e20 = n_order_phase;
    for (ls = 2; ls <= _e20; ++ls) {
      { const int _e21 = n_layer;
      for (i = n_cloud_top; i <= _e21; ++i) {
        { const int _e22 = n_cloud_profile(i);
        for (ll = 1; ll <= _e22; ++ll) {
          l = i_cloud_profile(ll, i);
          phase_fnc_cloud(l, i, ls) = (phase_fnc_cloud(l, i, (ls - 1)) * asymmetry_process(l, i));
        } }
      } }
    } }
    if (l_rescale) {
      if ((i_parametrization_ice == ip_ice_fu_solar)) {
        { const int _e23 = n_layer;
        for (i = n_cloud_top; i <= _e23; ++i) {
          { const int _e24 = n_cloud_profile(i);
          for (ll = 1; ll <= _e24; ++ll) {
            l = i_cloud_profile(ll, i);
            forward_scatter_cloud(l, i) = fmin2(forward_scatter_cloud(l, i), (k_ext_scat_cloud(l, i) * fipow(asymmetry_process(l, i), ((n_order_forward - 1)))));
          } }
        } }
      } else {
        { const int _e25 = n_layer;
        for (i = n_cloud_top; i <= _e25; ++i) {
          { const int _e26 = n_cloud_profile(i);
          for (ll = 1; ll <= _e26; ++ll) {
            l = i_cloud_profile(ll, i);
            forward_scatter_cloud(l, i) = (k_ext_scat_cloud(l, i) * fipow(asymmetry_process(l, i), n_order_forward));
          } }
        } }
      }
    }
    if (l_solar_phf) {
      { const int _e27 = n_layer;
      for (i = n_cloud_top; i <= _e27; ++i) {
        { const int _e28 = n_direction;
        for (id = 1; id <= _e28; ++id) {
          { const int _e29 = n_cloud_profile(i);
          for (ll = 1; ll <= _e29; ++ll) {
            l = i_cloud_profile(ll, i);
            p_legendre_ls_m1(l) = 1.0;
            p_legendre_ls(l) = cos_sol_view(l, id);
            ks_phf(l) = (k_ext_scat_cloud(l, i) * asymmetry_process(l, i));
            phase_fnc_solar_cloud(l, i, id) = (k_ext_scat_cloud(l, i) + ((ks_phf(l) * p_legendre_ls(l)) * static_cast<double>(((2 * 1) + 1))));
          } }
          { const int _e30 = n_order_phase_solar;
          for (ls = 2; ls <= _e30; ++ls) {
            cnst1 = (1.0 - (1.0 / static_cast<double>(ls)));
            { const int _e31 = n_cloud_profile(i);
            for (ll = 1; ll <= _e31; ++ll) {
              l = i_cloud_profile(ll, i);
              p_legendre_tmp(l) = p_legendre_ls(l);
              p_legendre_ls(l) = (((((1.0 + cnst1)) * p_legendre_ls(l)) * cos_sol_view(l, id)) - (cnst1 * p_legendre_ls_m1(l)));
              p_legendre_ls_m1(l) = p_legendre_tmp(l);
              ks_phf(l) = (ks_phf(l) * asymmetry_process(l, i));
              phase_fnc_solar_cloud(l, i, id) = (phase_fnc_solar_cloud(l, i, id) + ((ks_phf(l) * p_legendre_ls(l)) * static_cast<double>(((2 * ls) + 1))));
            } }
          } }
        } }
        if (l_rescale) {
          { const int _e32 = n_cloud_profile(i);
          for (ll = 1; ll <= _e32; ++ll) {
            l = i_cloud_profile(ll, i);
            forward_solar_cloud(l, i) = (ks_phf(l) * asymmetry_process(l, i));
          } }
        }
      } }
    }
  } else if (((!l_henyey_greenstein_pf) && (((((i_parametrization_ice == ip_slingo_schr_ice_phf)) || ((i_parametrization_ice == ip_ice_fu_phf))) || ((i_parametrization_ice == ip_ice_pade_2_phf)))))) {
    { const int _e33 = n_layer;
    for (i = n_cloud_top; i <= _e33; ++i) {
      if ((i_parametrization_ice == ip_slingo_schr_ice_phf)) {
        { const int _e34 = n_cloud_profile(i);
        for (ll = 1; ll <= _e34; ++ll) {
          l = i_cloud_profile(ll, i);
          k_ext_tot_cloud(l, i) = (ice_mass_frac(l, i) * ((ice_cloud_parameter(1) + (ice_cloud_parameter(2) / dim_char_ice(l, i)))));
          k_ext_scat_cloud(l, i) = (k_ext_tot_cloud(l, i) * (((1.0 - ice_cloud_parameter(3)) - (ice_cloud_parameter(4) * dim_char_ice(l, i)))));
        } }
        { const int _e35 = n_order_phase;
        for (ls = 1; ls <= _e35; ++ls) {
          { const int _e36 = n_cloud_profile(i);
          for (ll = 1; ll <= _e36; ++ll) {
            l = i_cloud_profile(ll, i);
            phase_fnc_cloud(l, i, ls) = (k_ext_scat_cloud(l, i) * ((ice_cloud_parameter(((2 * ls) + 3)) + (ice_cloud_parameter(((2 * ls) + 4)) * dim_char_ice(l, i)))));
          } }
        } }
        ls = n_order_forward;
        { const int _e37 = n_cloud_profile(i);
        for (ll = 1; ll <= _e37; ++ll) {
          l = i_cloud_profile(ll, i);
          forward_scatter_cloud(l, i) = (k_ext_scat_cloud(l, i) * ((ice_cloud_parameter(((2 * ls) + 3)) + (ice_cloud_parameter(((2 * ls) + 4)) * dim_char_ice(l, i)))));
        } }
      } else if ((i_parametrization_ice == ip_ice_fu_phf)) {
        { const int _e38 = n_cloud_profile(i);
        for (ll = 1; ll <= _e38; ++ll) {
          l = i_cloud_profile(ll, i);
          x = (dim_char_ice(l, i) / ice_cloud_parameter(4));
          k_ext_tot_cloud(l, i) = (ice_mass_frac(l, i) * ((((((ice_cloud_parameter(3) / x) + ice_cloud_parameter(2))) / x) + ice_cloud_parameter(1))));
          x = (dim_char_ice(l, i) / ice_cloud_parameter(9));
          k_ext_scat_cloud(l, i) = (k_ext_tot_cloud(l, i) * ((1.0 - ((ice_cloud_parameter(5) + (x * ((ice_cloud_parameter(6) + (x * ((ice_cloud_parameter(7) + (x * ice_cloud_parameter(8)))))))))))));
        } }
        { const int _e39 = n_order_phase;
        for (ls = 1; ls <= _e39; ++ls) {
          { const int _e40 = n_cloud_profile(i);
          for (ll = 1; ll <= _e40; ++ll) {
            l = i_cloud_profile(ll, i);
            x = (dim_char_ice(l, i) / ice_cloud_parameter(((5 * ls) + 9)));
            phase_fnc_cloud(l, i, ls) = (k_ext_scat_cloud(l, i) * ((ice_cloud_parameter(((5 * ls) + 5)) + (x * ((ice_cloud_parameter(((5 * ls) + 6)) + (x * ((ice_cloud_parameter(((5 * ls) + 7)) + (x * ice_cloud_parameter(((5 * ls) + 8))))))))))));
          } }
        } }
        ls = n_order_forward;
        { const int _e41 = n_cloud_profile(i);
        for (ll = 1; ll <= _e41; ++ll) {
          l = i_cloud_profile(ll, i);
          x = (dim_char_ice(l, i) / ice_cloud_parameter(((5 * ls) + 9)));
          forward_scatter_cloud(l, i) = (k_ext_scat_cloud(l, i) * ((ice_cloud_parameter(((5 * ls) + 5)) + (x * ((ice_cloud_parameter(((5 * ls) + 6)) + (x * ((ice_cloud_parameter(((5 * ls) + 7)) + (x * ice_cloud_parameter(((5 * ls) + 8))))))))))));
        } }
      } else if ((i_parametrization_ice == ip_ice_pade_2_phf)) {
        { const int _e42 = n_cloud_profile(i);
        for (ll = 1; ll <= _e42; ++ll) {
          l = i_cloud_profile(ll, i);
          k_ext_tot_cloud(l, i) = ((ice_mass_frac(l, i) * ((ice_cloud_parameter(1) + (dim_char_ice(l, i) * ((ice_cloud_parameter(2) + (dim_char_ice(l, i) * ice_cloud_parameter(3)))))))) / ((1.0e+00 + (dim_char_ice(l, i) * ((ice_cloud_parameter(4) + (dim_char_ice(l, i) * ((ice_cloud_parameter(5) + (dim_char_ice(l, i) * ice_cloud_parameter(6)))))))))));
          k_ext_scat_cloud(l, i) = (k_ext_tot_cloud(l, i) * ((1.0e+00 - (((ice_cloud_parameter(7) + (dim_char_ice(l, i) * ((ice_cloud_parameter(8) + (dim_char_ice(l, i) * ice_cloud_parameter(9))))))) / ((1.0e+00 + (dim_char_ice(l, i) * ((ice_cloud_parameter(10) + (dim_char_ice(l, i) * ice_cloud_parameter(11)))))))))));
        } }
        { const int _e43 = n_order_phase;
        for (ls = 1; ls <= _e43; ++ls) {
          { const int _e44 = n_cloud_profile(i);
          for (ll = 1; ll <= _e44; ++ll) {
            l = i_cloud_profile(ll, i);
            phase_fnc_cloud(l, i, ls) = ((k_ext_scat_cloud(l, i) * ((ice_cloud_parameter(((5 * ls) + 7)) + (dim_char_ice(l, i) * ((ice_cloud_parameter(((5 * ls) + 8)) + (dim_char_ice(l, i) * ice_cloud_parameter(((5 * ls) + 9))))))))) / ((1.0e+00 + (dim_char_ice(l, i) * ((ice_cloud_parameter(((5 * ls) + 10)) + (dim_char_ice(l, i) * ice_cloud_parameter(((5 * ls) + 11)))))))));
          } }
        } }
        ls = n_order_forward;
        { const int _e45 = n_cloud_profile(i);
        for (ll = 1; ll <= _e45; ++ll) {
          l = i_cloud_profile(ll, i);
          forward_scatter_cloud(l, i) = ((k_ext_scat_cloud(l, i) * ((ice_cloud_parameter(((5 * ls) + 7)) + (dim_char_ice(l, i) * ((ice_cloud_parameter(((5 * ls) + 8)) + (dim_char_ice(l, i) * ice_cloud_parameter(((5 * ls) + 9))))))))) / ((1.0e+00 + (dim_char_ice(l, i) * ((ice_cloud_parameter(((5 * ls) + 10)) + (dim_char_ice(l, i) * ice_cloud_parameter(((5 * ls) + 11)))))))));
        } }
      }
      if (l_solar_phf) {
        { const int _e46 = n_direction;
        for (id = 1; id <= _e46; ++id) {
          { const int _e47 = n_cloud_profile(i);
          for (ll = 1; ll <= _e47; ++ll) {
            l = i_cloud_profile(ll, i);
            p_legendre_ls_m1(l) = 1.0;
            p_legendre_ls(l) = cos_sol_view(l, id);
            phase_fnc_solar_cloud(l, i, id) = (k_ext_scat_cloud(l, i) + ((phase_fnc_cloud(l, i, 1) * p_legendre_ls(l)) * static_cast<double>(((2 * 1) + 1))));
          } }
          { const int _e48 = n_order_phase_solar;
          for (ls = 2; ls <= _e48; ++ls) {
            if (l_lanczos) {
              smoothing = std::cos(((static_cast<double>(ls) * pi) / ((2.0 * n_order_phase_solar))));
            } else {
              smoothing = 1.0e+00;
            }
            cnst1 = (1.0 - (1.0 / static_cast<double>(ls)));
            { const int _e49 = n_cloud_profile(i);
            for (ll = 1; ll <= _e49; ++ll) {
              l = i_cloud_profile(ll, i);
              p_legendre_tmp(l) = p_legendre_ls(l);
              p_legendre_ls(l) = (((((1.0 + cnst1)) * p_legendre_ls(l)) * cos_sol_view(l, id)) - (cnst1 * p_legendre_ls_m1(l)));
              p_legendre_ls_m1(l) = p_legendre_tmp(l);
              { const auto _c50 = i_parametrization_ice;
              if (_c50 == ip_slingo_schr_ice_phf) {
                phf_tmp = (ice_cloud_parameter(((2 * ls) + 3)) + (dim_char_ice(l, i) * ice_cloud_parameter(((2 * ls) + 4))));
              }
              else if (_c50 == ip_ice_fu_phf) {
                x = (dim_char_ice(l, i) / ice_cloud_parameter(((5 * ls) + 9)));
                phf_tmp = ((ice_cloud_parameter(((5 * ls) + 5)) + (x * ((ice_cloud_parameter(((5 * ls) + 6)) + (x * ((ice_cloud_parameter(((5 * ls) + 7)) + (x * ice_cloud_parameter(((5 * ls) + 8)))))))))));
              }
              else if (_c50 == ip_ice_pade_2_phf) {
                phf_tmp = (((ice_cloud_parameter(((5 * ls) + 7)) + (dim_char_ice(l, i) * ((ice_cloud_parameter(((5 * ls) + 8)) + (dim_char_ice(l, i) * ice_cloud_parameter(((5 * ls) + 9)))))))) / ((1.0e+00 + (dim_char_ice(l, i) * ((ice_cloud_parameter(((5 * ls) + 10)) + (dim_char_ice(l, i) * ice_cloud_parameter(((5 * ls) + 11)))))))));
              }
              }
              ks_phf(l) = (k_ext_scat_cloud(l, i) * phf_tmp);
              phase_fnc_solar_cloud(l, i, id) = (phase_fnc_solar_cloud(l, i, id) + (((ks_phf(l) * p_legendre_ls(l)) * static_cast<double>(((2 * ls) + 1))) * smoothing));
            } }
          } }
        } }
        if (l_rescale) {
          ls = (n_order_phase_solar + 1);
          if (l_lanczos) {
            smoothing = std::cos(((static_cast<double>(n_order_phase_solar) * pi) / ((2.0 * n_order_phase_solar))));
          } else {
            smoothing = 1.0e+00;
          }
          { const int _e51 = n_cloud_profile(i);
          for (ll = 1; ll <= _e51; ++ll) {
            l = i_cloud_profile(ll, i);
            { const auto _c52 = i_parametrization_ice;
            if (_c52 == ip_slingo_schr_ice_phf) {
              phf_tmp = (ice_cloud_parameter(((2 * ls) + 3)) + (dim_char_ice(l, i) * ice_cloud_parameter(((2 * ls) + 4))));
            }
            else if (_c52 == ip_ice_fu_phf) {
              x = (dim_char_ice(l, i) / ice_cloud_parameter(((5 * ls) + 9)));
              phf_tmp = ((ice_cloud_parameter(((5 * ls) + 5)) + (x * ((ice_cloud_parameter(((5 * ls) + 6)) + (x * ((ice_cloud_parameter(((5 * ls) + 7)) + (x * ice_cloud_parameter(((5 * ls) + 8)))))))))));
            }
            else if (_c52 == ip_ice_pade_2_phf) {
              phf_tmp = (((ice_cloud_parameter(((5 * ls) + 7)) + (dim_char_ice(l, i) * ((ice_cloud_parameter(((5 * ls) + 8)) + (dim_char_ice(l, i) * ice_cloud_parameter(((5 * ls) + 9)))))))) / ((1.0e+00 + (dim_char_ice(l, i) * ((ice_cloud_parameter(((5 * ls) + 10)) + (dim_char_ice(l, i) * ice_cloud_parameter(((5 * ls) + 11)))))))));
            }
            }
            forward_solar_cloud(l, i) = ((k_ext_scat_cloud(l, i) * phf_tmp) * smoothing);
          } }
        }
      }
    } }
  } else if ((i_parametrization_ice == ip_ice_unparametrized)) {
    prsc_opt_prop(ierr, n_profile, n_cloud_top, n_layer, l_rescale, n_order_forward, l_henyey_greenstein_pf, n_order_phase, p.p, density.p, n_opt_level_cloud_prsc, ice_pressure_prsc.p, ice_absorption_prsc.p, ice_scattering_prsc.p, ice_phase_fnc_prsc.p, k_ext_tot_cloud.p, k_ext_scat_cloud.p, phase_fnc_cloud.p, forward_scatter_cloud.p, forward_solar_cloud.p, l_solar_phf, n_order_phase_solar, n_direction, cos_sol_view.p, phase_fnc_solar_cloud.p, nd_profile, nd_radiance_profile, nd_layer, id_ct, nd_layer, nd_direction, nd_profile_prsc, nd_opt_level_prsc, nd_phase_term, nd_max_order);
    { const int _e53 = n_layer;
    for (i = n_cloud_top; i <= _e53; ++i) {
      { const int _e54 = n_cloud_profile(i);
      for (ll = 1; ll <= _e54; ++ll) {
        l = i_cloud_profile(ll, i);
        k_ext_tot_cloud(l, i) = (k_ext_tot_cloud(l, i) + k_ext_scat_cloud(l, i));
      } }
    } }
  } else {
    cmessage = (std::string("*** Error: An invalid parametrization ") + std::string("of ice crystals has been used."));
    ierr = i_err_fatal;
    throw std::runtime_error("opt_prop_ice_cloud: error exit (ereport): " + ftrim(cmessage));
  }
}

}  // namespace lfric::physics
