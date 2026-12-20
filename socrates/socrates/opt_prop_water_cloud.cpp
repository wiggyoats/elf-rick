// opt_prop_water_cloud (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/opt_prop_water_cloud.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/opt_prop_pade_2_mod.hpp"
#include "physics/socrates/prsc_opt_prop.hpp"

namespace lfric::physics {

// opt_prop_water_cloud (opt_prop_water_cloud.f90 lines 36-668)
void opt_prop_water_cloud(int& ierr, int n_profile, int n_layer, int n_cloud_top, int* n_cloud_profile_p, int* i_cloud_profile_p, int n_order_phase, lg l_rescale, int n_order_forward, lg l_henyey_greenstein_pf, lg l_solar_phf, lg l_lanczos, int n_order_phase_solar, int n_direction, double* cos_sol_view_p, int i_parametrization_drop, double* cloud_parameter_p, double* liq_water_mass_frac_p, double* radius_effect_p, double* p_p, double* density_p, int n_opt_level_cloud_prsc, double* drop_pressure_prsc_p, double* drop_absorption_prsc_p, double* drop_scattering_prsc_p, double* drop_phase_fnc_prsc_p, double* k_ext_tot_cloud_p, double* k_ext_scat_cloud_p, double* phase_fnc_cloud_p, double* forward_scatter_cloud_p, double* forward_solar_cloud_p, double* phase_fnc_solar_cloud_p, int nd_profile, int nd_radiance_profile, int nd_layer, int id_ct, int nd_direction, int nd_phase_term, int nd_max_order, int nd_cloud_parameter, int nd_profile_prsc, int nd_opt_level_prsc) {
  using rad_pcf::i_err_fatal;
  using rad_pcf::ip_slingo_schrecker;
  using rad_pcf::ip_ackerman_stephens;
  using rad_pcf::ip_drop_pade_2;
  using rad_pcf::ip_drop_unparametrized;
  using rad_pcf::ip_ps_size_phf;
  using rad_pcf::ip_slingo_schr_phf;
  using rad_ccf::pi;
  using errormessagelength_mod::errormessagelength;
  Fa<int, 1> n_cloud_profile(n_cloud_profile_p, id_ct, nd_layer);
  Fa<int, 2> i_cloud_profile(i_cloud_profile_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> cos_sol_view(cos_sol_view_p, 1, nd_radiance_profile, 1, nd_direction);
  Fa<double, 1> cloud_parameter(cloud_parameter_p, 1, nd_cloud_parameter);
  Fa<double, 2> liq_water_mass_frac(liq_water_mass_frac_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> radius_effect(radius_effect_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> p(p_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> density(density_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> drop_pressure_prsc(drop_pressure_prsc_p, 1, nd_profile_prsc, 1, nd_opt_level_prsc);
  Fa<double, 2> drop_absorption_prsc(drop_absorption_prsc_p, 1, nd_profile_prsc, 1, nd_opt_level_prsc);
  Fa<double, 2> drop_scattering_prsc(drop_scattering_prsc_p, 1, nd_profile_prsc, 1, nd_opt_level_prsc);
  Fa<double, 3> drop_phase_fnc_prsc(drop_phase_fnc_prsc_p, 1, nd_profile_prsc, 1, nd_opt_level_prsc, 1, nd_phase_term);
  Fa<double, 2> k_ext_tot_cloud(k_ext_tot_cloud_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> k_ext_scat_cloud(k_ext_scat_cloud_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 3> phase_fnc_cloud(phase_fnc_cloud_p, 1, nd_profile, id_ct, nd_layer, 1, nd_max_order);
  Fa<double, 2> forward_scatter_cloud(forward_scatter_cloud_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> forward_solar_cloud(forward_solar_cloud_p, 1, nd_radiance_profile, id_ct, nd_layer);
  Fa<double, 3> phase_fnc_solar_cloud(phase_fnc_solar_cloud_p, 1, nd_radiance_profile, id_ct, nd_layer, 1, nd_direction);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "OPT_PROP_WATER_CLOUD";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int id = uninit_value<int>();
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> asymmetry_process; asymmetry_process.allocate(1, nd_profile, id_ct, nd_layer);
  [[maybe_unused]] double phf_tmp = uninit_value<double>();
  [[maybe_unused]] Fal<double, 1> sz; sz.allocate(1, nd_radiance_profile);
  [[maybe_unused]] double smoothing = uninit_value<double>();
  [[maybe_unused]] double cnst1 = uninit_value<double>();
  [[maybe_unused]] Fal<double, 1> p_legendre_ls; p_legendre_ls.allocate(1, nd_radiance_profile);
  [[maybe_unused]] Fal<double, 1> p_legendre_ls_m1; p_legendre_ls_m1.allocate(1, nd_radiance_profile);
  [[maybe_unused]] Fal<double, 1> p_legendre_tmp; p_legendre_tmp.allocate(1, nd_radiance_profile);
  [[maybe_unused]] Fal<double, 1> ks_phf; ks_phf.allocate(1, nd_radiance_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  if ((((((n_order_phase == 1)) && ((i_parametrization_drop == ip_drop_pade_2))) && l_rescale) && ((n_order_forward == 2)))) {
    opt_prop_pade_2(id_ct, n_cloud_top, n_layer, n_cloud_profile, i_cloud_profile, cloud_parameter, liq_water_mass_frac, radius_effect, k_ext_tot_cloud, k_ext_scat_cloud, asymmetry_process, phase_fnc_cloud, forward_scatter_cloud);
  } else if ((((((i_parametrization_drop == ip_slingo_schrecker)) || ((i_parametrization_drop == ip_ackerman_stephens))) || ((i_parametrization_drop == ip_drop_pade_2))) || ((l_henyey_greenstein_pf && ((i_parametrization_drop == ip_slingo_schr_phf)))))) {
    { const auto _c1 = i_parametrization_drop;
    if (_c1 == ip_slingo_schrecker || _c1 == ip_slingo_schr_phf) {
      { const int _e2 = n_layer;
      for (i = n_cloud_top; i <= _e2; ++i) {
        { const int _e3 = n_cloud_profile(i);
        for (ll = 1; ll <= _e3; ++ll) {
          l = i_cloud_profile(ll, i);
          k_ext_tot_cloud(l, i) = (liq_water_mass_frac(l, i) * ((cloud_parameter(1) + (cloud_parameter(2) / radius_effect(l, i)))));
          k_ext_scat_cloud(l, i) = (k_ext_tot_cloud(l, i) * (((1.0e+00 - cloud_parameter(3)) - (cloud_parameter(4) * radius_effect(l, i)))));
          asymmetry_process(l, i) = (cloud_parameter(5) + (cloud_parameter(6) * radius_effect(l, i)));
          phase_fnc_cloud(l, i, 1) = (k_ext_scat_cloud(l, i) * asymmetry_process(l, i));
        } }
      } }
    }
    else if (_c1 == ip_ackerman_stephens) {
      { const int _e4 = n_layer;
      for (i = n_cloud_top; i <= _e4; ++i) {
        { const int _e5 = n_cloud_profile(i);
        for (ll = 1; ll <= _e5; ++ll) {
          l = i_cloud_profile(ll, i);
          k_ext_tot_cloud(l, i) = (liq_water_mass_frac(l, i) * ((cloud_parameter(1) + (cloud_parameter(2) * std::exp((cloud_parameter(3) * std::log(radius_effect(l, i))))))));
          k_ext_scat_cloud(l, i) = (k_ext_tot_cloud(l, i) * (((1.0e+00 - cloud_parameter(4)) - (cloud_parameter(5) * std::exp((cloud_parameter(6) * std::log(radius_effect(l, i))))))));
          asymmetry_process(l, i) = (cloud_parameter(7) + (cloud_parameter(8) * std::exp((cloud_parameter(9) * std::log(radius_effect(l, i))))));
          phase_fnc_cloud(l, i, 1) = (k_ext_scat_cloud(l, i) * asymmetry_process(l, i));
        } }
      } }
    }
    else if (_c1 == ip_drop_pade_2) {
      opt_prop_pade_2(id_ct, n_cloud_top, n_layer, n_cloud_profile, i_cloud_profile, cloud_parameter, liq_water_mass_frac, radius_effect, k_ext_tot_cloud, k_ext_scat_cloud, asymmetry_process, phase_fnc_cloud, Fa<double, 2>());
    }
    }
    { const int _e6 = n_order_phase;
    for (ls = 2; ls <= _e6; ++ls) {
      { const int _e7 = n_layer;
      for (i = n_cloud_top; i <= _e7; ++i) {
        { const int _e8 = n_cloud_profile(i);
        for (ll = 1; ll <= _e8; ++ll) {
          l = i_cloud_profile(ll, i);
          phase_fnc_cloud(l, i, ls) = (phase_fnc_cloud(l, i, (ls - 1)) * asymmetry_process(l, i));
        } }
      } }
    } }
    if (l_rescale) {
      { const int _e9 = n_layer;
      for (i = n_cloud_top; i <= _e9; ++i) {
        { const int _e10 = n_cloud_profile(i);
        for (ll = 1; ll <= _e10; ++ll) {
          l = i_cloud_profile(ll, i);
          forward_scatter_cloud(l, i) = (k_ext_scat_cloud(l, i) * fipow(asymmetry_process(l, i), n_order_forward));
        } }
      } }
    }
    if (l_solar_phf) {
      { const int _e11 = n_layer;
      for (i = n_cloud_top; i <= _e11; ++i) {
        { const int _e12 = n_direction;
        for (id = 1; id <= _e12; ++id) {
          { const int _e13 = n_cloud_profile(i);
          for (ll = 1; ll <= _e13; ++ll) {
            l = i_cloud_profile(ll, i);
            p_legendre_ls_m1(l) = 1.0e+00;
            p_legendre_ls(l) = cos_sol_view(l, id);
            ks_phf(l) = (k_ext_scat_cloud(l, i) * asymmetry_process(l, i));
            phase_fnc_solar_cloud(l, i, id) = (k_ext_scat_cloud(l, i) + ((ks_phf(l) * p_legendre_ls(l)) * static_cast<double>(((2 * 1) + 1))));
          } }
          { const int _e14 = n_order_phase_solar;
          for (ls = 2; ls <= _e14; ++ls) {
            cnst1 = (1.0e+00 - (1.0e+00 / static_cast<double>(ls)));
            { const int _e15 = n_cloud_profile(i);
            for (ll = 1; ll <= _e15; ++ll) {
              l = i_cloud_profile(ll, i);
              p_legendre_tmp(l) = p_legendre_ls(l);
              p_legendre_ls(l) = (((((1.0e+00 + cnst1)) * p_legendre_ls(l)) * cos_sol_view(l, id)) - (cnst1 * p_legendre_ls_m1(l)));
              p_legendre_ls_m1(l) = p_legendre_tmp(l);
              ks_phf(l) = (ks_phf(l) * asymmetry_process(l, i));
              phase_fnc_solar_cloud(l, i, id) = (phase_fnc_solar_cloud(l, i, id) + ((ks_phf(l) * p_legendre_ls(l)) * static_cast<double>(((2 * ls) + 1))));
            } }
          } }
        } }
        if (l_rescale) {
          { const int _e16 = n_cloud_profile(i);
          for (ll = 1; ll <= _e16; ++ll) {
            l = i_cloud_profile(ll, i);
            forward_solar_cloud(l, i) = (ks_phf(l) * asymmetry_process(l, i));
          } }
        }
      } }
    }
  } else if (((!l_henyey_greenstein_pf) && ((i_parametrization_drop == ip_slingo_schr_phf)))) {
    { const int _e17 = n_layer;
    for (i = n_cloud_top; i <= _e17; ++i) {
      { const int _e18 = n_cloud_profile(i);
      for (ll = 1; ll <= _e18; ++ll) {
        l = i_cloud_profile(ll, i);
        k_ext_tot_cloud(l, i) = (liq_water_mass_frac(l, i) * ((cloud_parameter(1) + (cloud_parameter(2) / radius_effect(l, i)))));
        k_ext_scat_cloud(l, i) = (k_ext_tot_cloud(l, i) * (((1.0e+00 - cloud_parameter(3)) - (cloud_parameter(4) * radius_effect(l, i)))));
      } }
      { const int _e19 = n_order_phase;
      for (ls = 1; ls <= _e19; ++ls) {
        { const int _e20 = n_cloud_profile(i);
        for (ll = 1; ll <= _e20; ++ll) {
          l = i_cloud_profile(ll, i);
          phase_fnc_cloud(l, i, ls) = (k_ext_scat_cloud(l, i) * ((cloud_parameter(((2 * ls) + 3)) + (cloud_parameter(((2 * ls) + 4)) * radius_effect(l, i)))));
        } }
      } }
      ls = n_order_forward;
      { const int _e21 = n_cloud_profile(i);
      for (ll = 1; ll <= _e21; ++ll) {
        l = i_cloud_profile(ll, i);
        forward_scatter_cloud(l, i) = (k_ext_scat_cloud(l, i) * ((cloud_parameter(((2 * ls) + 3)) + (cloud_parameter(((2 * ls) + 4)) * radius_effect(l, i)))));
      } }
      if (l_solar_phf) {
        { const int _e22 = n_direction;
        for (id = 1; id <= _e22; ++id) {
          { const int _e23 = n_cloud_profile(i);
          for (ll = 1; ll <= _e23; ++ll) {
            l = i_cloud_profile(ll, i);
            p_legendre_ls_m1(l) = 1.0e+00;
            p_legendre_ls(l) = cos_sol_view(l, id);
            phase_fnc_solar_cloud(l, i, id) = (k_ext_scat_cloud(l, i) + ((phase_fnc_cloud(l, i, 1) * p_legendre_ls(l)) * static_cast<double>(((2 * 1) + 1))));
          } }
          { const int _e24 = n_order_phase_solar;
          for (ls = 2; ls <= _e24; ++ls) {
            if (l_lanczos) {
              smoothing = std::cos(((static_cast<double>(ls) * pi) / ((2.0 * n_order_phase_solar))));
            } else {
              smoothing = 1.0e+00;
            }
            cnst1 = (1.0e+00 - (1.0e+00 / static_cast<double>(ls)));
            { const int _e25 = n_cloud_profile(i);
            for (ll = 1; ll <= _e25; ++ll) {
              l = i_cloud_profile(ll, i);
              p_legendre_tmp(l) = p_legendre_ls(l);
              p_legendre_ls(l) = (((((1.0e+00 + cnst1)) * p_legendre_ls(l)) * cos_sol_view(l, id)) - (cnst1 * p_legendre_ls_m1(l)));
              p_legendre_ls_m1(l) = p_legendre_tmp(l);
              phf_tmp = (cloud_parameter(((2 * ls) + 3)) + (radius_effect(l, i) * cloud_parameter(((2 * ls) + 4))));
              if ((ls == n_order_phase_solar)) phf_tmp = (0.5 * phf_tmp);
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
          { const int _e26 = n_cloud_profile(i);
          for (ll = 1; ll <= _e26; ++ll) {
            l = i_cloud_profile(ll, i);
            phf_tmp = (cloud_parameter(((2 * ls) + 3)) + (radius_effect(l, i) * cloud_parameter(((2 * ls) + 4))));
            forward_solar_cloud(l, i) = (((k_ext_scat_cloud(l, i) * 0.5) * phf_tmp) * smoothing);
          } }
        }
      }
    } }
  } else if (((!l_henyey_greenstein_pf) && ((i_parametrization_drop == ip_ps_size_phf)))) {
    { const int _e27 = n_layer;
    for (i = n_cloud_top; i <= _e27; ++i) {
      { const int _e28 = n_cloud_profile(i);
      for (ll = 1; ll <= _e28; ++ll) {
        l = i_cloud_profile(ll, i);
        sz(l) = (radius_effect(l, i) / cloud_parameter(1));
        sz(l) = fmax2(0.2, fmin2(sz(l), 1.0));
        k_ext_tot_cloud(l, i) = (liq_water_mass_frac(l, i) * (((((cloud_parameter(3) / fipow(sz(l), 3)) + (cloud_parameter(4) / fipow(sz(l), 2))) + (cloud_parameter(5) / fipow(sz(l), 1))) + cloud_parameter(6))));
        k_ext_scat_cloud(l, i) = (k_ext_tot_cloud(l, i) * ((((((1.0e+00 - cloud_parameter(7)) - (cloud_parameter(8) * sz(l))) - (cloud_parameter(9) * fipow(sz(l), 2))) - (cloud_parameter(10) * fipow(sz(l), 3))) - (cloud_parameter(11) * fipow(sz(l), 4)))));
      } }
      { const int _e29 = n_order_phase;
      for (ls = 1; ls <= _e29; ++ls) {
        { const int _e30 = n_cloud_profile(i);
        for (ll = 1; ll <= _e30; ++ll) {
          l = i_cloud_profile(ll, i);
          phase_fnc_cloud(l, i, ls) = ((k_ext_scat_cloud(l, i) * ((((((cloud_parameter(((5 * ls) + 7)) / fipow(sz(l), 4)) + (cloud_parameter(((5 * ls) + 8)) / fipow(sz(l), 3))) + (cloud_parameter(((5 * ls) + 9)) / fipow(sz(l), 2))) + (cloud_parameter(((5 * ls) + 10)) / sz(l))) + cloud_parameter(((5 * ls) + 11))))) * std::exp((-((cloud_parameter(2) * static_cast<double>(ls)) / sz(l)))));
        } }
      } }
      ls = n_order_forward;
      { const int _e31 = n_cloud_profile(i);
      for (ll = 1; ll <= _e31; ++ll) {
        l = i_cloud_profile(ll, i);
        forward_scatter_cloud(l, i) = ((k_ext_scat_cloud(l, i) * ((((((cloud_parameter(((5 * ls) + 7)) / fipow(sz(l), 4)) + (cloud_parameter(((5 * ls) + 8)) / fipow(sz(l), 3))) + (cloud_parameter(((5 * ls) + 9)) / fipow(sz(l), 2))) + (cloud_parameter(((5 * ls) + 10)) / sz(l))) + cloud_parameter(((5 * ls) + 11))))) * std::exp((-((cloud_parameter(2) * static_cast<double>(ls)) / sz(l)))));
      } }
      if (l_solar_phf) {
        { const int _e32 = n_direction;
        for (id = 1; id <= _e32; ++id) {
          { const int _e33 = n_cloud_profile(i);
          for (ll = 1; ll <= _e33; ++ll) {
            l = i_cloud_profile(ll, i);
            p_legendre_ls_m1(l) = 1.0e+00;
            p_legendre_ls(l) = cos_sol_view(l, id);
            phase_fnc_solar_cloud(l, i, id) = (k_ext_scat_cloud(l, i) + ((phase_fnc_cloud(l, i, 1) * p_legendre_ls(l)) * static_cast<double>(((2 * 1) + 1))));
          } }
          { const int _e34 = n_order_phase_solar;
          for (ls = 2; ls <= _e34; ++ls) {
            if (l_lanczos) {
              smoothing = std::cos(((static_cast<double>(ls) * pi) / ((2.0 * n_order_phase_solar))));
            } else {
              smoothing = 1.0e+00;
            }
            cnst1 = (1.0e+00 - (1.0e+00 / static_cast<double>(ls)));
            { const int _e35 = n_cloud_profile(i);
            for (ll = 1; ll <= _e35; ++ll) {
              l = i_cloud_profile(ll, i);
              p_legendre_tmp(l) = p_legendre_ls(l);
              p_legendre_ls(l) = (((((1.0e+00 + cnst1)) * p_legendre_ls(l)) * cos_sol_view(l, id)) - (cnst1 * p_legendre_ls_m1(l)));
              p_legendre_ls_m1(l) = p_legendre_tmp(l);
              phf_tmp = (((((((cloud_parameter(((5 * ls) + 7)) / fipow(sz(l), 4)) + (cloud_parameter(((5 * ls) + 8)) / fipow(sz(l), 3))) + (cloud_parameter(((5 * ls) + 9)) / fipow(sz(l), 2))) + (cloud_parameter(((5 * ls) + 10)) / sz(l))) + cloud_parameter(((5 * ls) + 11)))) * std::exp((-((cloud_parameter(2) * static_cast<double>(ls)) / sz(l)))));
              if ((ls == n_order_phase_solar)) phf_tmp = (0.5 * phf_tmp);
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
          { const int _e36 = n_cloud_profile(i);
          for (ll = 1; ll <= _e36; ++ll) {
            l = i_cloud_profile(ll, i);
            phf_tmp = (((((((cloud_parameter(((5 * ls) + 7)) / fipow(sz(l), 4)) + (cloud_parameter(((5 * ls) + 8)) / fipow(sz(l), 3))) + (cloud_parameter(((5 * ls) + 9)) / fipow(sz(l), 2))) + (cloud_parameter(((5 * ls) + 10)) / sz(l))) + cloud_parameter(((5 * ls) + 11)))) * std::exp((-((cloud_parameter(2) * static_cast<double>(ls)) / sz(l)))));
            forward_solar_cloud(l, i) = (((k_ext_scat_cloud(l, i) * 0.5) * phf_tmp) * smoothing);
          } }
        }
      }
    } }
  } else if ((i_parametrization_drop == ip_drop_unparametrized)) {
    prsc_opt_prop(ierr, n_profile, n_cloud_top, n_layer, l_rescale, n_order_forward, l_henyey_greenstein_pf, n_order_phase, p.p, density.p, n_opt_level_cloud_prsc, drop_pressure_prsc.p, drop_absorption_prsc.p, drop_scattering_prsc.p, drop_phase_fnc_prsc.p, k_ext_tot_cloud.p, k_ext_scat_cloud.p, phase_fnc_cloud.p, forward_scatter_cloud.p, forward_solar_cloud.p, l_solar_phf, n_order_phase_solar, n_direction, cos_sol_view.p, phase_fnc_solar_cloud.p, nd_profile, nd_radiance_profile, nd_layer, id_ct, nd_layer, nd_direction, nd_profile_prsc, nd_opt_level_prsc, nd_phase_term, nd_max_order);
    { const int _e37 = n_layer;
    for (i = n_cloud_top; i <= _e37; ++i) {
      { const int _e38 = n_cloud_profile(i);
      for (ll = 1; ll <= _e38; ++ll) {
        l = i_cloud_profile(ll, i);
        k_ext_tot_cloud(l, i) = (k_ext_tot_cloud(l, i) + k_ext_scat_cloud(l, i));
      } }
    } }
  } else {
    cmessage = (std::string("*** Error: An invalid parametrization ") + std::string("of cloud droplets has been selected."));
    ierr = i_err_fatal;
    throw std::runtime_error("opt_prop_water_cloud: error exit (ereport): " + ftrim(cmessage));
  }
}

}  // namespace lfric::physics
