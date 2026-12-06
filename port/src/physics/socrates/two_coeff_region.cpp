// two_coeff_region (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/two_coeff_region.hpp"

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

// two_coeff_region (two_coeff_region.f90 lines 28-455)
void two_coeff_region(int& ierr, strctrl& control, int n_profile, int n_layer, int n_cloud_top, int i_2stream, int n_source_coeff, int n_cloud_type, double* frac_cloud_p, int n_region, int* i_region_cloud_p, double* frac_region_p, double* phase_fnc_clr_p, double* omega_clr_p, double* tau_clr_dir_p, double* tau_clr_p, double* phase_fnc_p, double* omega_p, double* tau_dir_p, double* tau_p, int isolir, double* sec_0_p, strsphgeo& sph, double* trans_p, double* reflect_p, double* trans_0_dir_p, double* trans_0_p, double* source_coeff_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_max_order, int nd_source_coeff, int nd_cloud_type, int nd_region) {
  using rad_pcf::ip_solar;
  using rad_pcf::ip_region_clear;
  using rad_pcf::ip_direct_noscaling;
  using rad_pcf::ip_direct_csr_scaling;
  Fa<double, 3> frac_cloud(frac_cloud_p, 1, nd_profile, id_ct, nd_layer, 1, nd_cloud_type);
  Fa<int, 1> i_region_cloud(i_region_cloud_p, 1, nd_cloud_type);
  Fa<double, 3> frac_region(frac_region_p, 1, nd_profile, id_ct, nd_layer, 1, nd_region);
  Fa<double, 3> phase_fnc_clr(phase_fnc_clr_p, 1, nd_profile, 1, nd_layer_clr, 1, nd_max_order);
  Fa<double, 2> omega_clr(omega_clr_p, 1, nd_profile, 1, nd_layer_clr);
  Fa<double, 2> tau_clr_dir(tau_clr_dir_p, 1, nd_profile, 1, nd_layer_clr);
  Fa<double, 2> tau_clr(tau_clr_p, 1, nd_profile, 1, nd_layer_clr);
  Fa<double, 4> phase_fnc(phase_fnc_p, 1, nd_profile, id_ct, nd_layer, 1, nd_max_order, 0, nd_cloud_type);
  Fa<double, 3> omega(omega_p, 1, nd_profile, id_ct, nd_layer, 0, nd_cloud_type);
  Fa<double, 3> tau_dir(tau_dir_p, 1, nd_profile, id_ct, nd_layer, 0, nd_cloud_type);
  Fa<double, 3> tau(tau_p, 1, nd_profile, id_ct, nd_layer, 0, nd_cloud_type);
  Fa<double, 1> sec_0(sec_0_p, 1, nd_profile);
  Fa<double, 3> trans(trans_p, 1, nd_profile, 1, nd_layer, 1, nd_region);
  Fa<double, 3> reflect(reflect_p, 1, nd_profile, 1, nd_layer, 1, nd_region);
  Fa<double, 3> trans_0_dir(trans_0_dir_p, 1, nd_profile, 1, nd_layer, 1, nd_region);
  Fa<double, 3> trans_0(trans_0_p, 1, nd_profile, 1, nd_layer, 1, nd_region);
  Fa<double, 4> source_coeff(source_coeff_p, 1, nd_profile, 1, nd_layer, 1, nd_source_coeff, 1, nd_region);
  constexpr double tiny_frac = std::numeric_limits<double>::min();
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "TWO_COEFF_REGION";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i_region = uninit_value<int>();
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
  [[maybe_unused]] Fal<double, 1> tmp_inv; tmp_inv.allocate(1, nd_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  two_coeff(ierr, control, n_profile, 1, (n_cloud_top - 1), i_2stream, phase_fnc_clr.p, omega_clr.p, tau_clr_dir.p, tau_clr.p, isolir, sec_0.p, sph.common.path_div.p, &trans(1, 1, ip_region_clear), &reflect(1, 1, ip_region_clear), &trans_0_dir(1, 1, ip_region_clear), &trans_0(1, 1, ip_region_clear), &source_coeff(1, 1, 1, ip_region_clear), nd_profile, 1, nd_layer_clr, 1, nd_layer, nd_source_coeff);
  two_coeff(ierr, control, n_profile, n_cloud_top, n_layer, i_2stream, phase_fnc.p, omega.p, tau_dir.p, tau.p, isolir, sec_0.p, sph.common.path_div.p, &trans(1, 1, ip_region_clear), &reflect(1, 1, ip_region_clear), &trans_0_dir(1, 1, ip_region_clear), &trans_0(1, 1, ip_region_clear), &source_coeff(1, 1, 1, ip_region_clear), nd_profile, id_ct, nd_layer, 1, nd_layer, nd_source_coeff);
  { const int _e1 = n_region;
  for (i_region = 1; i_region <= _e1; ++i_region) {
    if ((i_region != ip_region_clear)) {
      if ((isolir == ip_solar)) {
        { const int _e2 = n_layer;
        for (i = n_cloud_top; i <= _e2; ++i) {
          { const int _e3 = n_profile;
          for (l = 1; l <= _e3; ++l) {
            trans(l, i, i_region) = 0.0e+00;
            reflect(l, i, i_region) = 0.0e+00;
            trans_0(l, i, i_region) = 0.0e+00;
            trans_0_dir(l, i, i_region) = 0.0e+00;
          } }
        } }
      } else {
        { const int _e4 = n_layer;
        for (i = n_cloud_top; i <= _e4; ++i) {
          { const int _e5 = n_profile;
          for (l = 1; l <= _e5; ++l) {
            trans(l, i, i_region) = 0.0e+00;
            reflect(l, i, i_region) = 0.0e+00;
          } }
        } }
      }
      { const int _e6 = n_source_coeff;
      for (j = 1; j <= _e6; ++j) {
        { const int _e7 = n_layer;
        for (i = n_cloud_top; i <= _e7; ++i) {
          { const int _e8 = n_profile;
          for (l = 1; l <= _e8; ++l) {
            source_coeff(l, i, j, i_region) = 0.0e+00;
          } }
        } }
      } }
    }
  } }
  { const int _e9 = n_cloud_type;
  for (k = 1; k <= _e9; ++k) {
    i_region = i_region_cloud(k);
    { const int _e10 = n_layer;
    for (i = n_cloud_top; i <= _e10; ++i) {
      n_list = 0;
      { const int _e11 = n_profile;
      for (l = 1; l <= _e11; ++l) {
        if ((frac_cloud(l, i, k) > tiny_frac)) {
          n_list = (n_list + 1);
          l_list(n_list) = l;
        }
      } }
      if ((n_list > 0)) {
        { const int _e12 = n_list;
        for (l = 1; l <= _e12; ++l) {
          tau_gathered(l, 1) = tau(l_list(l), i, k);
          omega_gathered(l, 1) = omega(l_list(l), i, k);
          asymmetry_gathered(l, 1) = phase_fnc(l_list(l), i, 1, k);
        } }
        if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
          { const int _e13 = n_list;
          for (l = 1; l <= _e13; ++l) {
            tau_gathered_dir(l, 1) = tau_dir(l_list(l), i, k);
          } }
        }
        if ((isolir == ip_solar)) {
          if (control.l_spherical_solar) {
            { const int _e14 = n_list;
            for (l = 1; l <= _e14; ++l) {
              path_div_gathered(l, 1) = sph.common.path_div(l_list(l), i);
            } }
          } else {
            { const int _e15 = n_list;
            for (l = 1; l <= _e15; ++l) {
              sec_0_gathered(l) = sec_0(l_list(l));
            } }
          }
        }
        two_coeff(ierr, control, n_list, i, i, i_2stream, asymmetry_gathered.p, omega_gathered.p, tau_gathered_dir.p, tau_gathered.p, isolir, sec_0_gathered.p, path_div_gathered.p, trans_temp.p, reflect_temp.p, trans_0_temp_dir.p, trans_0_temp.p, source_coeff_temp.p, nd_profile, i, i, i, i, nd_source_coeff);
        { const int _e16 = n_list;
        for (l = 1; l <= _e16; ++l) {
          ll = l_list(l);
          trans(ll, i, i_region) = (trans(ll, i, i_region) + (frac_cloud(ll, i, k) * trans_temp(l, 1)));
          reflect(ll, i, i_region) = (reflect(ll, i, i_region) + (frac_cloud(ll, i, k) * reflect_temp(l, 1)));
        } }
        { const int _e17 = n_source_coeff;
        for (j = 1; j <= _e17; ++j) {
          { const int _e18 = n_list;
          for (l = 1; l <= _e18; ++l) {
            ll = l_list(l);
            source_coeff(ll, i, j, i_region) = (source_coeff(ll, i, j, i_region) + (frac_cloud(ll, i, k) * source_coeff_temp(l, 1, j)));
          } }
        } }
        if ((isolir == ip_solar)) {
          { const int _e19 = n_list;
          for (l = 1; l <= _e19; ++l) {
            ll = l_list(l);
            trans_0(ll, i, i_region) = (trans_0(ll, i, i_region) + (frac_cloud(ll, i, k) * trans_0_temp(l, 1)));
          } }
          if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
            { const int _e20 = n_list;
            for (l = 1; l <= _e20; ++l) {
              ll = l_list(l);
              trans_0_dir(ll, i, i_region) = (trans_0_dir(ll, i, i_region) + (frac_cloud(ll, i, k) * trans_0_temp_dir(l, 1)));
            } }
          }
        }
      }
    } }
  } }
  { const int _e21 = n_region;
  for (i_region = 1; i_region <= _e21; ++i_region) {
    if ((i_region != ip_region_clear)) {
      { const int _e22 = n_layer;
      for (i = n_cloud_top; i <= _e22; ++i) {
        n_list = 0;
        { const int _e23 = n_profile;
        for (l = 1; l <= _e23; ++l) {
          if ((frac_region(l, i, i_region) > tiny_frac)) {
            n_list = (n_list + 1);
            l_list(n_list) = l;
          }
        } }
        if ((isolir == ip_solar)) {
          { const int _e24 = n_list;
          for (l = 1; l <= _e24; ++l) {
            ll = l_list(l);
            tmp_inv(l) = (1.0 / frac_region(ll, i, i_region));
            trans(ll, i, i_region) = (trans(ll, i, i_region) * tmp_inv(l));
            reflect(ll, i, i_region) = (reflect(ll, i, i_region) * tmp_inv(l));
            trans_0(ll, i, i_region) = (trans_0(ll, i, i_region) * tmp_inv(l));
          } }
          if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
            { const int _e25 = n_list;
            for (l = 1; l <= _e25; ++l) {
              ll = l_list(l);
              trans_0_dir(ll, i, i_region) = (trans_0_dir(ll, i, i_region) * tmp_inv(l));
            } }
          }
        } else {
          { const int _e26 = n_list;
          for (l = 1; l <= _e26; ++l) {
            ll = l_list(l);
            tmp_inv(l) = (1.0 / frac_region(ll, i, i_region));
            trans(ll, i, i_region) = (trans(ll, i, i_region) * tmp_inv(l));
            reflect(ll, i, i_region) = (reflect(ll, i, i_region) * tmp_inv(l));
          } }
        }
        { const int _e27 = n_source_coeff;
        for (j = 1; j <= _e27; ++j) {
          { const int _e28 = n_list;
          for (l = 1; l <= _e28; ++l) {
            ll = l_list(l);
            source_coeff(ll, i, j, i_region) = (source_coeff(ll, i, j, i_region) * tmp_inv(l));
          } }
        } }
      } }
    }
  } }
}

}  // namespace lfric::physics
