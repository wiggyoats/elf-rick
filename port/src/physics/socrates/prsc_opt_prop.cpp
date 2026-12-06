// prsc_opt_prop (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/prsc_opt_prop.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/prsc_gather_spline.hpp"

namespace lfric::physics {

// prsc_opt_prop (prsc_opt_prop.f90 lines 29-426)
void prsc_opt_prop(int& ierr, int n_profile, int i_first_layer, int i_last_layer, lg l_rescale, int n_order_forward, lg l_henyey_greenstein_pf, int n_order_phase, double* p_p, double* density_p, int n_opt_level_prsc, double* prsc_pressure_p, double* prsc_absorption_p, double* prsc_scattering_p, double* prsc_phase_fnc_p, double* k_ext_tot_p, double* k_ext_scat_p, double* phase_fnc_p, double* forward_scatter_p, double* forward_solar_p, lg l_solar_phf, int n_order_phase_solar, int n_direction, double* mu_v_p, double* phase_fnc_solar_p, int nd_profile, int nd_radiance_profile, int nd_layer, int id_1, int id_2, int nd_direction, int nd_profile_prsc, int nd_opt_level_prsc, int nd_phase_term, int nd_max_order) {
  Fa<double, 2> p(p_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> density(density_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> prsc_pressure(prsc_pressure_p, 1, nd_opt_level_prsc);
  Fa<double, 2> prsc_absorption(prsc_absorption_p, 1, nd_profile_prsc, 1, nd_opt_level_prsc);
  Fa<double, 2> prsc_scattering(prsc_scattering_p, 1, nd_profile_prsc, 1, nd_opt_level_prsc);
  Fa<double, 3> prsc_phase_fnc(prsc_phase_fnc_p, 1, nd_profile_prsc, 1, nd_opt_level_prsc, 1, nd_phase_term);
  Fa<double, 2> k_ext_tot(k_ext_tot_p, 1, nd_profile, id_1, id_2);
  Fa<double, 2> k_ext_scat(k_ext_scat_p, 1, nd_profile, id_1, id_2);
  Fa<double, 3> phase_fnc(phase_fnc_p, 1, nd_profile, id_1, id_2, 1, nd_max_order);
  Fa<double, 2> forward_scatter(forward_scatter_p, 1, nd_profile, id_1, id_2);
  Fa<double, 2> forward_solar(forward_solar_p, 1, nd_profile, id_1, id_2);
  Fa<double, 2> mu_v(mu_v_p, 1, nd_profile, 1, nd_direction);
  Fa<double, 3> phase_fnc_solar(phase_fnc_solar_p, 1, nd_radiance_profile, id_1, id_2, 1, nd_direction);
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int id = uninit_value<int>();
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] int n_order_required = uninit_value<int>();
  [[maybe_unused]] double cnst1 = uninit_value<double>();
  [[maybe_unused]] Fal<double, 1> p_legendre_ls; p_legendre_ls.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> p_legendre_ls_m1; p_legendre_ls_m1.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> p_legendre_tmp; p_legendre_tmp.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 2> asymmetry; asymmetry.allocate(1, nd_profile, id_1, id_2);
  [[maybe_unused]] Fal<double, 2> phf_coeff; phf_coeff.allocate(1, nd_profile, id_1, id_2);
  prsc_gather_spline(ierr, n_profile, i_first_layer, i_last_layer, p.p, n_opt_level_prsc, prsc_pressure.p, prsc_absorption.p, k_ext_tot.p, nd_profile, nd_layer, id_1, id_2, nd_profile_prsc, nd_opt_level_prsc);
  prsc_gather_spline(ierr, n_profile, i_first_layer, i_last_layer, p.p, n_opt_level_prsc, prsc_pressure.p, prsc_scattering.p, k_ext_scat.p, nd_profile, nd_layer, id_1, id_2, nd_profile_prsc, nd_opt_level_prsc);
  { const int _e1 = i_last_layer;
  for (i = i_first_layer; i <= _e1; ++i) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      k_ext_scat(l, i) = fmax2(0.0, (k_ext_scat(l, i) / density(l, i)));
      k_ext_tot(l, i) = fmax2(0.0, (k_ext_tot(l, i) / density(l, i)));
    } }
  } }
  if (l_henyey_greenstein_pf) {
    prsc_gather_spline(ierr, n_profile, i_first_layer, i_last_layer, p.p, n_opt_level_prsc, prsc_pressure.p, &prsc_phase_fnc(1, 1, 1), asymmetry.p, nd_profile, nd_layer, id_1, id_2, nd_profile_prsc, nd_opt_level_prsc);
    { const int _e3 = i_last_layer;
    for (i = i_first_layer; i <= _e3; ++i) {
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        phase_fnc(l, i, 1) = (k_ext_scat(l, i) * asymmetry(l, i));
      } }
    } }
    { const int _e5 = n_order_phase;
    for (ls = 2; ls <= _e5; ++ls) {
      { const int _e6 = i_last_layer;
      for (i = i_first_layer; i <= _e6; ++i) {
        { const int _e7 = n_profile;
        for (l = 1; l <= _e7; ++l) {
          phase_fnc(l, i, ls) = (phase_fnc(l, i, (ls - 1)) * asymmetry(l, i));
        } }
      } }
    } }
    if (l_rescale) {
      if ((n_order_forward == n_order_phase)) {
        { const int _e8 = i_last_layer;
        for (i = i_first_layer; i <= _e8; ++i) {
          { const int _e9 = n_profile;
          for (l = 1; l <= _e9; ++l) {
            forward_scatter(l, i) = phase_fnc(l, i, n_order_phase);
          } }
        } }
      } else if ((n_order_forward == (n_order_phase + 1))) {
        { const int _e10 = i_last_layer;
        for (i = i_first_layer; i <= _e10; ++i) {
          { const int _e11 = n_profile;
          for (l = 1; l <= _e11; ++l) {
            forward_scatter(l, i) = (phase_fnc(l, i, n_order_phase) * asymmetry(l, i));
          } }
        } }
      } else {
        { const int _e12 = i_last_layer;
        for (i = i_first_layer; i <= _e12; ++i) {
          { const int _e13 = n_profile;
          for (l = 1; l <= _e13; ++l) {
            forward_scatter(l, i) = (k_ext_scat(l, i) * fipow(asymmetry(l, i), n_order_forward));
          } }
        } }
      }
    }
  } else {
    if (l_rescale) {
      n_order_required = std::max<int>(n_order_phase, n_order_forward);
    } else {
      n_order_required = n_order_phase;
    }
    { const int _e14 = n_order_required;
    for (ls = 1; ls <= _e14; ++ls) {
      prsc_gather_spline(ierr, n_profile, i_first_layer, i_last_layer, p.p, n_opt_level_prsc, prsc_pressure.p, &prsc_phase_fnc(1, 1, ls), &phase_fnc(1, 1, ls), nd_profile, nd_layer, id_1, id_2, nd_profile_prsc, nd_opt_level_prsc);
      { const int _e15 = i_last_layer;
      for (i = i_first_layer; i <= _e15; ++i) {
        { const int _e16 = n_profile;
        for (l = 1; l <= _e16; ++l) {
          phase_fnc(l, i, ls) = (k_ext_scat(l, i) * phase_fnc(l, i, ls));
        } }
      } }
    } }
    if (l_rescale) {
      { const int _e17 = i_last_layer;
      for (i = i_first_layer; i <= _e17; ++i) {
        { const int _e18 = n_profile;
        for (l = 1; l <= _e18; ++l) {
          forward_scatter(l, i) = phase_fnc(l, i, n_order_forward);
        } }
      } }
    }
  }
  if (l_solar_phf) {
    { const int _e19 = n_direction;
    for (id = 1; id <= _e19; ++id) {
      prsc_gather_spline(ierr, n_profile, i_first_layer, i_last_layer, p.p, n_opt_level_prsc, prsc_pressure.p, &prsc_phase_fnc(1, 1, 1), phf_coeff.p, nd_profile, nd_layer, id_1, id_2, nd_profile_prsc, nd_opt_level_prsc);
      { const int _e20 = n_profile;
      for (l = 1; l <= _e20; ++l) {
        p_legendre_ls_m1(l) = 1.0e+00;
        p_legendre_ls(l) = mu_v(l, id);
      } }
      { const int _e21 = i_last_layer;
      for (i = i_first_layer; i <= _e21; ++i) {
        { const int _e22 = n_profile;
        for (l = 1; l <= _e22; ++l) {
          phase_fnc_solar(l, i, id) = (1.0e+00 + ((phf_coeff(l, i) * p_legendre_ls(l)) * static_cast<double>(((2 * 1) + 1))));
        } }
      } }
      { const int _e23 = n_order_phase_solar;
      for (ls = 2; ls <= _e23; ++ls) {
        if (l_henyey_greenstein_pf) {
          { const int _e24 = i_last_layer;
          for (i = i_first_layer; i <= _e24; ++i) {
            { const int _e25 = n_profile;
            for (l = 1; l <= _e25; ++l) {
              phf_coeff(l, i) = (phf_coeff(l, i) * asymmetry(l, i));
            } }
          } }
        } else {
          prsc_gather_spline(ierr, n_profile, i_first_layer, i_last_layer, p.p, n_opt_level_prsc, prsc_pressure.p, &prsc_phase_fnc(1, 1, ls), phf_coeff.p, nd_profile, nd_layer, id_1, id_2, nd_profile_prsc, nd_opt_level_prsc);
        }
        cnst1 = (1.0e+00 - (1.0e+00 / static_cast<double>(ls)));
        { const int _e26 = n_profile;
        for (l = 1; l <= _e26; ++l) {
          p_legendre_tmp(l) = p_legendre_ls(l);
          p_legendre_ls(l) = (((((1.0e+00 + cnst1)) * p_legendre_ls(l)) * mu_v(l, id)) - (cnst1 * p_legendre_ls_m1(l)));
          p_legendre_ls_m1(l) = p_legendre_tmp(l);
        } }
        { const int _e27 = i_last_layer;
        for (i = i_first_layer; i <= _e27; ++i) {
          { const int _e28 = n_profile;
          for (l = 1; l <= _e28; ++l) {
            phase_fnc_solar(l, i, id) = (phase_fnc_solar(l, i, id) + ((phf_coeff(l, i) * p_legendre_ls(l)) * static_cast<double>(((2 * ls) + 1))));
          } }
        } }
      } }
      { const int _e29 = i_last_layer;
      for (i = i_first_layer; i <= _e29; ++i) {
        { const int _e30 = n_profile;
        for (l = 1; l <= _e30; ++l) {
          phase_fnc_solar(l, i, id) = (phase_fnc_solar(l, i, id) * k_ext_scat(l, i));
        } }
      } }
      if (l_rescale) {
        if (l_henyey_greenstein_pf) {
          { const int _e31 = i_last_layer;
          for (i = i_first_layer; i <= _e31; ++i) {
            { const int _e32 = n_profile;
            for (l = 1; l <= _e32; ++l) {
              phf_coeff(l, i) = (phf_coeff(l, i) * asymmetry(l, i));
            } }
          } }
        } else {
          ls = (n_order_phase_solar + 1);
          prsc_gather_spline(ierr, n_profile, i_first_layer, i_last_layer, p.p, n_opt_level_prsc, prsc_pressure.p, &prsc_phase_fnc(1, 1, ls), phf_coeff.p, nd_profile, nd_layer, id_1, id_2, nd_profile_prsc, nd_opt_level_prsc);
        }
        { const int _e33 = i_last_layer;
        for (i = i_first_layer; i <= _e33; ++i) {
          { const int _e34 = n_profile;
          for (l = 1; l <= _e34; ++l) {
            forward_solar(l, i) = (k_ext_scat(l, i) * phf_coeff(l, i));
          } }
        } }
      }
    } }
  }
}

}  // namespace lfric::physics
