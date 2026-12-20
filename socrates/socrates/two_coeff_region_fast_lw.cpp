// two_coeff_region_fast_lw (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/two_coeff_region_fast_lw.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/two_coeff_fast_lw.hpp"

namespace lfric::physics {

// two_coeff_region_fast_lw (two_coeff_region_fast_lw.f90 lines 28-310)
void two_coeff_region_fast_lw(int& ierr, int n_profile, int n_layer, int n_cloud_top, lg l_ir_source_quad, int n_source_coeff, int n_cloud_type, double* frac_cloud_p, int n_region, int* i_region_cloud_p, double* frac_region_p, double* tau_clr_p, double* tau_p, int isolir, double* trans_p, double* reflect_p, double* source_coeff_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_source_coeff, int nd_cloud_type, int nd_region) {
  using rad_pcf::i_err_fatal;
  using rad_pcf::ip_infra_red;
  using rad_pcf::ip_region_clear;
  using errormessagelength_mod::errormessagelength;
  Fa<double, 3> frac_cloud(frac_cloud_p, 1, nd_profile, 1, nd_layer, 1, nd_cloud_type);
  Fa<int, 1> i_region_cloud(i_region_cloud_p, 1, nd_cloud_type);
  Fa<double, 3> frac_region(frac_region_p, 1, nd_profile, 1, nd_layer, 1, nd_region);
  Fa<double, 2> tau_clr(tau_clr_p, 1, nd_profile, 1, nd_layer_clr);
  Fa<double, 3> tau(tau_p, 1, nd_profile, id_ct, nd_layer, 0, nd_cloud_type);
  Fa<double, 3> trans(trans_p, 1, nd_profile, 1, nd_layer, 1, nd_region);
  Fa<double, 3> reflect(reflect_p, 1, nd_profile, 1, nd_layer, 1, nd_region);
  Fa<double, 4> source_coeff(source_coeff_p, 1, nd_profile, 1, nd_layer, 1, nd_source_coeff, 1, nd_region);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "TWO_COEFF_REGION_FAST_LW";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i_region = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> trans_temp; trans_temp.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 3> source_coeff_temp; source_coeff_temp.allocate(1, nd_profile, 1, nd_layer, 1, nd_source_coeff);
  [[maybe_unused]] int n_list = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> l_list; l_list.allocate(1, nd_profile);
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> tau_gathered; tau_gathered.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 1> tmp_inv; tmp_inv.allocate(1, nd_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  if ((isolir != ip_infra_red)) {
    cmessage = "*** Erroneous use of non-scattering code.";
    ierr = i_err_fatal;
    throw std::runtime_error("two_coeff_region_fast_lw: error exit (ereport): " + ftrim(cmessage));
  }
  two_coeff_fast_lw(n_profile, 1, (n_cloud_top - 1), l_ir_source_quad, tau_clr.p, &trans(1, 1, ip_region_clear), &source_coeff(1, 1, 1, ip_region_clear), nd_profile, nd_layer, 1, nd_layer_clr, nd_source_coeff);
  two_coeff_fast_lw(n_profile, n_cloud_top, n_layer, l_ir_source_quad, tau_clr.p, &trans(1, 1, ip_region_clear), &source_coeff(1, 1, 1, ip_region_clear), nd_profile, nd_layer, id_ct, nd_layer, nd_source_coeff);
  { const int _e1 = n_layer;
  for (i = 1; i <= _e1; ++i) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      reflect(l, i, ip_region_clear) = 0.0e+00;
    } }
  } }
  { const int _e3 = n_region;
  for (i_region = 1; i_region <= _e3; ++i_region) {
    if ((i_region != ip_region_clear)) {
      { const int _e4 = n_layer;
      for (i = n_cloud_top; i <= _e4; ++i) {
        { const int _e5 = n_profile;
        for (l = 1; l <= _e5; ++l) {
          trans(l, i, i_region) = 0.0e+00;
          reflect(l, i, i_region) = 0.0e+00;
        } }
      } }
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
        if ((frac_cloud(l, i, k) > 0.0e+00)) {
          n_list = (n_list + 1);
          l_list(n_list) = l;
        }
      } }
      if ((n_list > 0)) {
        { const int _e12 = n_list;
        for (l = 1; l <= _e12; ++l) {
          tau_gathered(l, i) = tau(l_list(l), i, k);
        } }
        two_coeff_fast_lw(n_list, i, i, l_ir_source_quad, tau_gathered.p, trans_temp.p, source_coeff_temp.p, nd_profile, nd_layer, id_ct, nd_layer, nd_source_coeff);
        { const int _e13 = n_list;
        for (ll = 1; ll <= _e13; ++ll) {
          l = l_list(ll);
          trans(l, i, i_region) = (trans(l, i, i_region) + (frac_cloud(l, i, k) * trans_temp(ll, i)));
        } }
        { const int _e14 = n_source_coeff;
        for (j = 1; j <= _e14; ++j) {
          { const int _e15 = n_list;
          for (ll = 1; ll <= _e15; ++ll) {
            l = l_list(ll);
            source_coeff(l, i, j, i_region) = (source_coeff(l, i, j, i_region) + (frac_cloud(l, i, k) * source_coeff_temp(ll, i, j)));
          } }
        } }
      }
    } }
  } }
  { const int _e16 = n_region;
  for (i_region = 1; i_region <= _e16; ++i_region) {
    if ((i_region != ip_region_clear)) {
      { const int _e17 = n_layer;
      for (i = n_cloud_top; i <= _e17; ++i) {
        n_list = 0;
        { const int _e18 = n_profile;
        for (l = 1; l <= _e18; ++l) {
          if ((frac_region(l, i, i_region) > 0.0e+00)) {
            n_list = (n_list + 1);
            l_list(n_list) = l;
          }
        } }
        { const int _e19 = n_list;
        for (ll = 1; ll <= _e19; ++ll) {
          l = l_list(ll);
          tmp_inv(ll) = (1.0e+00 / frac_region(l, i, i_region));
          trans(l, i, i_region) = (trans(l, i, i_region) * tmp_inv(ll));
        } }
        { const int _e20 = n_source_coeff;
        for (j = 1; j <= _e20; ++j) {
          { const int _e21 = n_list;
          for (ll = 1; ll <= _e21; ++ll) {
            l = l_list(ll);
            source_coeff(l, i, j, i_region) = (source_coeff(l, i, j, i_region) * tmp_inv(ll));
          } }
        } }
      } }
    }
  } }
}

}  // namespace lfric::physics
