// mixed_solar_source (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/mixed_solar_source.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"

namespace lfric::physics {

// mixed_solar_source (mixed_solar_source.f90 lines 30-409)
void mixed_solar_source(strctrl& control, strbound& bound, int n_profile, int n_layer, int n_cloud_top, double* flux_inc_direct_p, lg l_scale_solar, double* adjust_solar_ke_p, double* trans_0_free_dir_p, double* trans_0_free_p, double* source_coeff_free_p, double* g_ff_p, double* g_fc_p, double* g_cf_p, double* g_cc_p, double* trans_0_cloud_dir_p, double* trans_0_cloud_p, double* source_coeff_cloud_p, double* flux_direct_p, double* flux_direct_ground_cloud_p, double* s_up_free_p, double* s_down_free_p, double* s_up_cloud_p, double* s_down_cloud_p, int nd_profile, int nd_layer, int id_ct, int nd_source_coeff) {
  using rad_pcf::ip_direct_csr_scaling;
  using rad_pcf::ip_direct_noscaling;
  using rad_pcf::ip_scf_solar_down;
  using rad_pcf::ip_scf_solar_up;
  Fa<double, 1> flux_inc_direct(flux_inc_direct_p, 1, nd_profile);
  Fa<double, 2> adjust_solar_ke(adjust_solar_ke_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> trans_0_free_dir(trans_0_free_dir_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> trans_0_free(trans_0_free_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 3> source_coeff_free(source_coeff_free_p, 1, nd_profile, 1, nd_layer, 1, nd_source_coeff);
  Fa<double, 2> g_ff(g_ff_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> g_fc(g_fc_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> g_cf(g_cf_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> g_cc(g_cc_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> trans_0_cloud_dir(trans_0_cloud_dir_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> trans_0_cloud(trans_0_cloud_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 3> source_coeff_cloud(source_coeff_cloud_p, 1, nd_profile, 1, nd_layer, 1, nd_source_coeff);
  Fa<double, 2> flux_direct(flux_direct_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 1> flux_direct_ground_cloud(flux_direct_ground_cloud_p, 1, nd_profile);
  Fa<double, 2> s_up_free(s_up_free_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_down_free(s_down_free_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_up_cloud(s_up_cloud_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_down_cloud(s_down_cloud_p, 1, nd_profile, 1, nd_layer);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "MIXED_SOLAR_SOURCE";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] Fal<double, 1> solar_top_free; solar_top_free.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> solar_top_cloud; solar_top_cloud.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> solar_base_free; solar_base_free.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> solar_base_cloud; solar_base_cloud.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 2> flux_direct_dir; flux_direct_dir.allocate(1, nd_profile, 0, nd_layer);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_profile;
  for (l = 1; l <= _e1; ++l) {
    flux_direct(l, 0) = flux_inc_direct(l);
  } }
  if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      flux_direct_dir(l, 0) = flux_inc_direct(l);
    } }
  }
  if (l_scale_solar) {
    { const int _e3 = (n_cloud_top - 1);
    for (i = 1; i <= _e3; ++i) {
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        flux_direct(l, i) = ((flux_direct(l, (i - 1)) * trans_0_free(l, i)) * adjust_solar_ke(l, i));
        s_up_free(l, i) = (source_coeff_free(l, i, ip_scf_solar_up) * flux_direct(l, (i - 1)));
        s_down_free(l, i) = ((((source_coeff_free(l, i, ip_scf_solar_down) - trans_0_free(l, i))) * flux_direct(l, (i - 1))) + flux_direct(l, i));
      } }
    } }
    if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
      { const int _e5 = (n_cloud_top - 1);
      for (i = 1; i <= _e5; ++i) {
        { const int _e6 = n_profile;
        for (l = 1; l <= _e6; ++l) {
          flux_direct_dir(l, i) = ((flux_direct_dir(l, (i - 1)) * trans_0_free_dir(l, i)) * adjust_solar_ke(l, i));
        } }
      } }
    }
  } else {
    { const int _e7 = (n_cloud_top - 1);
    for (i = 1; i <= _e7; ++i) {
      { const int _e8 = n_profile;
      for (l = 1; l <= _e8; ++l) {
        flux_direct(l, i) = (flux_direct(l, (i - 1)) * trans_0_free(l, i));
        s_up_free(l, i) = (source_coeff_free(l, i, ip_scf_solar_up) * flux_direct(l, (i - 1)));
        s_down_free(l, i) = (source_coeff_free(l, i, ip_scf_solar_down) * flux_direct(l, (i - 1)));
      } }
    } }
    if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
      { const int _e9 = (n_cloud_top - 1);
      for (i = 1; i <= _e9; ++i) {
        { const int _e10 = n_profile;
        for (l = 1; l <= _e10; ++l) {
          flux_direct_dir(l, i) = (flux_direct_dir(l, (i - 1)) * trans_0_free_dir(l, i));
        } }
      } }
    }
  }
  { const int _e11 = n_profile;
  for (l = 1; l <= _e11; ++l) {
    solar_base_free(l) = flux_direct(l, (n_cloud_top - 1));
    solar_base_cloud(l) = 0.0e+00;
  } }
  { const int _e12 = n_layer;
  for (i = n_cloud_top; i <= _e12; ++i) {
    { const int _e13 = n_profile;
    for (l = 1; l <= _e13; ++l) {
      solar_top_cloud(l) = ((g_cc(l, (i - 1)) * solar_base_cloud(l)) + (g_fc(l, (i - 1)) * solar_base_free(l)));
      solar_top_free(l) = ((g_ff(l, (i - 1)) * solar_base_free(l)) + (g_cf(l, (i - 1)) * solar_base_cloud(l)));
    } }
    if (l_scale_solar) {
      { const int _e14 = n_profile;
      for (l = 1; l <= _e14; ++l) {
        solar_base_free(l) = ((solar_top_free(l) * trans_0_free(l, i)) * adjust_solar_ke(l, i));
        solar_base_cloud(l) = ((solar_top_cloud(l) * trans_0_cloud(l, i)) * adjust_solar_ke(l, i));
        s_up_free(l, i) = (source_coeff_free(l, i, ip_scf_solar_up) * solar_top_free(l));
        s_down_free(l, i) = ((((source_coeff_free(l, i, ip_scf_solar_down) - trans_0_free(l, i))) * solar_top_free(l)) + solar_base_free(l));
        s_up_cloud(l, i) = (source_coeff_cloud(l, i, ip_scf_solar_up) * solar_top_cloud(l));
        s_down_cloud(l, i) = ((((source_coeff_cloud(l, i, ip_scf_solar_down) - trans_0_cloud(l, i))) * solar_top_cloud(l)) + solar_base_cloud(l));
      } }
    } else {
      { const int _e15 = n_profile;
      for (l = 1; l <= _e15; ++l) {
        solar_base_free(l) = (solar_top_free(l) * trans_0_free(l, i));
        solar_base_cloud(l) = (solar_top_cloud(l) * trans_0_cloud(l, i));
        s_up_free(l, i) = (source_coeff_free(l, i, ip_scf_solar_up) * solar_top_free(l));
        s_down_free(l, i) = (source_coeff_free(l, i, ip_scf_solar_down) * solar_top_free(l));
        s_up_cloud(l, i) = (source_coeff_cloud(l, i, ip_scf_solar_up) * solar_top_cloud(l));
        s_down_cloud(l, i) = (source_coeff_cloud(l, i, ip_scf_solar_down) * solar_top_cloud(l));
      } }
    }
    { const int _e16 = n_profile;
    for (l = 1; l <= _e16; ++l) {
      flux_direct(l, i) = (solar_base_free(l) + solar_base_cloud(l));
    } }
  } }
  if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
    { const int _e17 = n_profile;
    for (l = 1; l <= _e17; ++l) {
      solar_base_free(l) = flux_direct_dir(l, (n_cloud_top - 1));
      solar_base_cloud(l) = 0.0e+00;
    } }
    { const int _e18 = n_layer;
    for (i = n_cloud_top; i <= _e18; ++i) {
      { const int _e19 = n_profile;
      for (l = 1; l <= _e19; ++l) {
        solar_top_cloud(l) = ((g_cc(l, (i - 1)) * solar_base_cloud(l)) + (g_fc(l, (i - 1)) * solar_base_free(l)));
        solar_top_free(l) = ((g_ff(l, (i - 1)) * solar_base_free(l)) + (g_cf(l, (i - 1)) * solar_base_cloud(l)));
      } }
      if (l_scale_solar) {
        { const int _e20 = n_profile;
        for (l = 1; l <= _e20; ++l) {
          solar_base_free(l) = ((solar_top_free(l) * trans_0_free_dir(l, i)) * adjust_solar_ke(l, i));
          solar_base_cloud(l) = ((solar_top_cloud(l) * trans_0_cloud_dir(l, i)) * adjust_solar_ke(l, i));
        } }
      } else {
        { const int _e21 = n_profile;
        for (l = 1; l <= _e21; ++l) {
          solar_base_free(l) = (solar_top_free(l) * trans_0_free_dir(l, i));
          solar_base_cloud(l) = (solar_top_cloud(l) * trans_0_cloud_dir(l, i));
        } }
      }
      { const int _e22 = n_profile;
      for (l = 1; l <= _e22; ++l) {
        flux_direct_dir(l, i) = (solar_base_free(l) + solar_base_cloud(l));
      } }
    } }
    { const int _e23 = n_layer;
    for (i = 0; i <= _e23; ++i) {
      { const int _e24 = n_profile;
      for (l = 1; l <= _e24; ++l) {
        flux_direct(l, i) = flux_direct_dir(l, i);
      } }
    } }
  }
  { const int _e25 = n_profile;
  for (l = 1; l <= _e25; ++l) {
    flux_direct_ground_cloud(l) = solar_base_cloud(l);
  } }
  if (control.l_orog) {
    {
      const auto _l35 = fview(flux_direct.sec<1>(RG(1, n_profile, 1), IX(n_layer)));
      const auto _v33 = fview(flux_direct.sec<1>(RG(1, n_profile, 1), IX(n_layer)));
      const auto _v34 = fview(bound.orog_corr.sec<1>(RG(1, n_profile, 1)));
      for (int _i26 = 1; _i26 <= _l35.ext[0]; ++_i26)
        _l35.at(_i26) = (_v33.at(_i26) * _v34.at(_i26));
    }
    {
      const auto _l45 = fview(flux_direct_ground_cloud.sec<1>(RG(1, n_profile, 1)));
      const auto _v43 = fview(flux_direct_ground_cloud.sec<1>(RG(1, n_profile, 1)));
      const auto _v44 = fview(bound.orog_corr.sec<1>(RG(1, n_profile, 1)));
      for (int _i36 = 1; _i36 <= _l45.ext[0]; ++_i36)
        _l45.at(_i36) = (_v43.at(_i36) * _v44.at(_i36));
    }
    {
      const auto _l56 = fview(s_down_free.sec<1>(RG(1, n_profile, 1), IX(n_layer)));
      const auto _v53 = fview(s_down_free.sec<1>(RG(1, n_profile, 1), IX(n_layer)));
      const auto _v54 = fview(solar_base_free.sec<1>(RG(1, n_profile, 1)));
      const auto _v55 = fview(bound.orog_corr.sec<1>(RG(1, n_profile, 1)));
      for (int _i46 = 1; _i46 <= _l56.ext[0]; ++_i46)
        _l56.at(_i46) = (_v53.at(_i46) + (_v54.at(_i46) * ((_v55.at(_i46) - 1.0))));
    }
    {
      const auto _l67 = fview(s_down_cloud.sec<1>(RG(1, n_profile, 1), IX(n_layer)));
      const auto _v64 = fview(s_down_cloud.sec<1>(RG(1, n_profile, 1), IX(n_layer)));
      const auto _v65 = fview(solar_base_cloud.sec<1>(RG(1, n_profile, 1)));
      const auto _v66 = fview(bound.orog_corr.sec<1>(RG(1, n_profile, 1)));
      for (int _i57 = 1; _i57 <= _l67.ext[0]; ++_i57)
        _l67.at(_i57) = (_v64.at(_i57) + (_v65.at(_i57) * ((_v66.at(_i57) - 1.0))));
    }
  }
}

}  // namespace lfric::physics
