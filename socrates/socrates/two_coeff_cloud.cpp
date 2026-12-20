// two_coeff_cloud (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/two_coeff_cloud.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/two_coeff.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"

namespace lfric::physics {

// two_coeff_cloud (two_coeff_cloud.f90 lines 29-323)
void two_coeff_cloud(int& ierr, strctrl& control, int n_profile, int i_layer_first, int i_layer_last, int i_2stream, int n_source_coeff, int n_cloud_type, double* frac_cloud_p, double* phase_fnc_cloud_p, double* omega_cloud_p, double* tau_cloud_dir_p, double* tau_cloud_p, int isolir, double* sec_0_p, strsphgeo& sph, double* trans_cloud_p, double* reflect_cloud_p, double* trans_0_cloud_dir_p, double* trans_0_cloud_p, double* source_coeff_cloud_p, int nd_profile, int nd_layer, int id_ct, int nd_max_order, int nd_source_coeff, int nd_cloud_type) {
  using rad_pcf::ip_solar;
  using rad_pcf::ip_direct_noscaling;
  using rad_pcf::ip_direct_csr_scaling;
  Fa<double, 3> frac_cloud(frac_cloud_p, 1, nd_profile, id_ct, nd_layer, 1, nd_cloud_type);
  Fa<double, 4> phase_fnc_cloud(phase_fnc_cloud_p, 1, nd_profile, id_ct, nd_layer, 1, nd_max_order, 1, nd_cloud_type);
  Fa<double, 3> omega_cloud(omega_cloud_p, 1, nd_profile, id_ct, nd_layer, 1, nd_cloud_type);
  Fa<double, 3> tau_cloud_dir(tau_cloud_dir_p, 1, nd_profile, id_ct, nd_layer, 1, nd_cloud_type);
  Fa<double, 3> tau_cloud(tau_cloud_p, 1, nd_profile, id_ct, nd_layer, 1, nd_cloud_type);
  Fa<double, 1> sec_0(sec_0_p, 1, nd_profile);
  Fa<double, 2> trans_cloud(trans_cloud_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> reflect_cloud(reflect_cloud_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> trans_0_cloud_dir(trans_0_cloud_dir_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> trans_0_cloud(trans_0_cloud_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 3> source_coeff_cloud(source_coeff_cloud_p, 1, nd_profile, 1, nd_layer, 1, nd_source_coeff);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "TWO_COEFF_CLOUD";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> trans_temp; trans_temp.allocate(1, nd_profile, 1, 1);
  [[maybe_unused]] Fal<double, 2> reflect_temp; reflect_temp.allocate(1, nd_profile, 1, 1);
  [[maybe_unused]] Fal<double, 2> trans_0_temp; trans_0_temp.allocate(1, nd_profile, 1, 1);
  [[maybe_unused]] Fal<double, 2> trans_0_temp_dir; trans_0_temp_dir.allocate(1, nd_profile, 1, 1);
  [[maybe_unused]] Fal<double, 3> source_coeff_temp; source_coeff_temp.allocate(1, nd_profile, 1, 1, 1, nd_source_coeff);
  [[maybe_unused]] int n_list = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> l_list; l_list.allocate(1, nd_profile);
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> tau_gathered; tau_gathered.allocate(1, nd_profile, 1, 1);
  [[maybe_unused]] Fal<double, 2> tau_gathered_dir; tau_gathered_dir.allocate(1, nd_profile, 1, 1);
  [[maybe_unused]] Fal<double, 2> omega_gathered; omega_gathered.allocate(1, nd_profile, 1, 1);
  [[maybe_unused]] Fal<double, 2> asymmetry_gathered; asymmetry_gathered.allocate(1, nd_profile, 1, 1);
  [[maybe_unused]] Fal<double, 1> sec_0_gathered; sec_0_gathered.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 2> path_div_gathered; path_div_gathered.allocate(1, nd_profile, 1, 1);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = i_layer_last;
  for (i = i_layer_first; i <= _e1; ++i) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      trans_cloud(l, i) = 0.0e+00;
      reflect_cloud(l, i) = 0.0e+00;
    } }
  } }
  { const int _e3 = n_source_coeff;
  for (j = 1; j <= _e3; ++j) {
    { const int _e4 = i_layer_last;
    for (i = i_layer_first; i <= _e4; ++i) {
      { const int _e5 = n_profile;
      for (l = 1; l <= _e5; ++l) {
        source_coeff_cloud(l, i, j) = 0.0e+00;
      } }
    } }
  } }
  if ((isolir == ip_solar)) {
    { const int _e6 = i_layer_last;
    for (i = i_layer_first; i <= _e6; ++i) {
      { const int _e7 = n_profile;
      for (l = 1; l <= _e7; ++l) {
        trans_0_cloud(l, i) = 0.0e+00;
      } }
    } }
    if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
      { const int _e8 = i_layer_last;
      for (i = i_layer_first; i <= _e8; ++i) {
        { const int _e9 = n_profile;
        for (l = 1; l <= _e9; ++l) {
          trans_0_cloud_dir(l, i) = 0.0e+00;
        } }
      } }
    }
  }
  { const int _e10 = n_cloud_type;
  for (k = 1; k <= _e10; ++k) {
    { const int _e11 = i_layer_last;
    for (i = i_layer_first; i <= _e11; ++i) {
      n_list = 0;
      { const int _e12 = n_profile;
      for (l = 1; l <= _e12; ++l) {
        if ((frac_cloud(l, i, k) > 0.0e+00)) {
          n_list = (n_list + 1);
          l_list(n_list) = l;
        }
      } }
      if ((n_list > 0)) {
        { const int _e13 = n_list;
        for (l = 1; l <= _e13; ++l) {
          tau_gathered(l, 1) = tau_cloud(l_list(l), i, k);
          omega_gathered(l, 1) = omega_cloud(l_list(l), i, k);
          asymmetry_gathered(l, 1) = phase_fnc_cloud(l_list(l), i, 1, k);
        } }
        if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
          { const int _e14 = n_list;
          for (l = 1; l <= _e14; ++l) {
            tau_gathered_dir(l, 1) = tau_cloud_dir(l_list(l), i, k);
          } }
        }
        if ((isolir == ip_solar)) {
          if (control.l_spherical_solar) {
            { const int _e15 = n_list;
            for (l = 1; l <= _e15; ++l) {
              path_div_gathered(l, 1) = sph.common.path_div(l_list(l), i);
            } }
          } else {
            { const int _e16 = n_list;
            for (l = 1; l <= _e16; ++l) {
              sec_0_gathered(l) = sec_0(l_list(l));
            } }
          }
        }
        two_coeff(ierr, control, n_list, i, i, i_2stream, asymmetry_gathered.p, omega_gathered.p, tau_gathered_dir.p, tau_gathered.p, isolir, sec_0_gathered.p, path_div_gathered.p, trans_temp.p, reflect_temp.p, trans_0_temp_dir.p, trans_0_temp.p, source_coeff_temp.p, nd_profile, i, i, i, i, nd_source_coeff);
        { const int _e17 = n_list;
        for (l = 1; l <= _e17; ++l) {
          ll = l_list(l);
          trans_cloud(ll, i) = (trans_cloud(ll, i) + (frac_cloud(ll, i, k) * trans_temp(l, 1)));
          reflect_cloud(ll, i) = (reflect_cloud(ll, i) + (frac_cloud(ll, i, k) * reflect_temp(l, 1)));
        } }
        { const int _e18 = n_source_coeff;
        for (j = 1; j <= _e18; ++j) {
          { const int _e19 = n_list;
          for (l = 1; l <= _e19; ++l) {
            ll = l_list(l);
            source_coeff_cloud(ll, i, j) = (source_coeff_cloud(ll, i, j) + (frac_cloud(ll, i, k) * source_coeff_temp(l, 1, j)));
          } }
        } }
        if ((isolir == ip_solar)) {
          { const int _e20 = n_list;
          for (l = 1; l <= _e20; ++l) {
            ll = l_list(l);
            trans_0_cloud(ll, i) = (trans_0_cloud(ll, i) + (frac_cloud(ll, i, k) * trans_0_temp(l, 1)));
          } }
          if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
            { const int _e21 = n_list;
            for (l = 1; l <= _e21; ++l) {
              ll = l_list(l);
              trans_0_cloud_dir(ll, i) = (trans_0_cloud_dir(ll, i) + (frac_cloud(ll, i, k) * trans_0_temp_dir(l, 1)));
            } }
          }
        }
      }
    } }
  } }
}

}  // namespace lfric::physics
