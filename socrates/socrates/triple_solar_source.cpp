// triple_solar_source (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/triple_solar_source.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"

namespace lfric::physics {

// triple_solar_source (triple_solar_source.f90 lines 30-422)
void triple_solar_source(strctrl& control, strbound& bound, int n_profile, int n_layer, int n_cloud_top, int n_region, double* flux_inc_direct_p, lg l_scale_solar, double* adjust_solar_ke_p, double* trans_0_dir_p, double* trans_0_p, double* source_coeff_p, double* v11_p, double* v12_p, double* v13_p, double* v21_p, double* v22_p, double* v23_p, double* v31_p, double* v32_p, double* v33_p, double* flux_direct_p, double* flux_direct_ground_p, double* s_up_p, double* s_down_p, int nd_profile, int nd_layer, int id_ct, int nd_source_coeff, int nd_region) {
  using rad_pcf::ip_direct_csr_scaling;
  using rad_pcf::ip_direct_noscaling;
  using rad_pcf::ip_region_clear;
  using rad_pcf::ip_region_conv;
  using rad_pcf::ip_region_strat;
  using rad_pcf::ip_scf_solar_down;
  using rad_pcf::ip_scf_solar_up;
  Fa<double, 1> flux_inc_direct(flux_inc_direct_p, 1, nd_profile);
  Fa<double, 2> adjust_solar_ke(adjust_solar_ke_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 3> trans_0_dir(trans_0_dir_p, 1, nd_profile, 1, nd_layer, 1, nd_region);
  Fa<double, 3> trans_0(trans_0_p, 1, nd_profile, 1, nd_layer, 1, nd_region);
  Fa<double, 4> source_coeff(source_coeff_p, 1, nd_profile, 1, nd_layer, 1, nd_source_coeff, 1, nd_region);
  Fa<double, 2> v11(v11_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> v12(v12_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> v13(v13_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> v21(v21_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> v22(v22_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> v23(v23_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> v31(v31_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> v32(v32_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> v33(v33_p, 1, nd_profile, (id_ct - 1), nd_layer);
  Fa<double, 2> flux_direct(flux_direct_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 2> flux_direct_ground(flux_direct_ground_p, 1, nd_profile, 1, nd_region);
  Fa<double, 3> s_up(s_up_p, 1, nd_profile, 1, nd_layer, 1, nd_region);
  Fa<double, 3> s_down(s_down_p, 1, nd_profile, 1, nd_layer, 1, nd_region);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "TRIPLE_SOLAR_SOURCE";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> solar_top; solar_top.allocate(1, nd_profile, 1, nd_region);
  [[maybe_unused]] Fal<double, 2> solar_base; solar_base.allocate(1, nd_profile, 1, nd_region);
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
        flux_direct(l, i) = ((flux_direct(l, (i - 1)) * trans_0(l, i, ip_region_clear)) * adjust_solar_ke(l, i));
        s_up(l, i, ip_region_clear) = (source_coeff(l, i, ip_scf_solar_up, ip_region_clear) * flux_direct(l, (i - 1)));
        s_down(l, i, ip_region_clear) = ((((source_coeff(l, i, ip_scf_solar_down, ip_region_clear) - trans_0(l, i, ip_region_clear))) * flux_direct(l, (i - 1))) + flux_direct(l, i));
      } }
    } }
    if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
      { const int _e5 = (n_cloud_top - 1);
      for (i = 1; i <= _e5; ++i) {
        { const int _e6 = n_profile;
        for (l = 1; l <= _e6; ++l) {
          flux_direct_dir(l, i) = ((flux_direct_dir(l, (i - 1)) * trans_0_dir(l, i, ip_region_clear)) * adjust_solar_ke(l, i));
        } }
      } }
    }
  } else {
    { const int _e7 = (n_cloud_top - 1);
    for (i = 1; i <= _e7; ++i) {
      { const int _e8 = n_profile;
      for (l = 1; l <= _e8; ++l) {
        flux_direct(l, i) = (flux_direct(l, (i - 1)) * trans_0(l, i, ip_region_clear));
        s_up(l, i, ip_region_clear) = (source_coeff(l, i, ip_scf_solar_up, ip_region_clear) * flux_direct(l, (i - 1)));
        s_down(l, i, ip_region_clear) = (source_coeff(l, i, ip_scf_solar_down, ip_region_clear) * flux_direct(l, (i - 1)));
      } }
    } }
    if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
      { const int _e9 = (n_cloud_top - 1);
      for (i = 1; i <= _e9; ++i) {
        { const int _e10 = n_profile;
        for (l = 1; l <= _e10; ++l) {
          flux_direct_dir(l, i) = (flux_direct_dir(l, (i - 1)) * trans_0_dir(l, i, ip_region_clear));
        } }
      } }
    }
  }
  { const int _e11 = n_profile;
  for (l = 1; l <= _e11; ++l) {
    solar_base(l, ip_region_clear) = flux_direct(l, (n_cloud_top - 1));
    solar_base(l, ip_region_strat) = 0.0e+00;
    solar_base(l, ip_region_conv) = 0.0e+00;
  } }
  { const int _e12 = n_layer;
  for (i = n_cloud_top; i <= _e12; ++i) {
    { const int _e13 = n_profile;
    for (l = 1; l <= _e13; ++l) {
      solar_top(l, ip_region_clear) = (((v11(l, (i - 1)) * solar_base(l, ip_region_clear)) + (v12(l, (i - 1)) * solar_base(l, ip_region_strat))) + (v13(l, (i - 1)) * solar_base(l, ip_region_conv)));
      solar_top(l, ip_region_strat) = (((v21(l, (i - 1)) * solar_base(l, ip_region_clear)) + (v22(l, (i - 1)) * solar_base(l, ip_region_strat))) + (v23(l, (i - 1)) * solar_base(l, ip_region_conv)));
      solar_top(l, ip_region_conv) = (((v31(l, (i - 1)) * solar_base(l, ip_region_clear)) + (v32(l, (i - 1)) * solar_base(l, ip_region_strat))) + (v33(l, (i - 1)) * solar_base(l, ip_region_conv)));
    } }
    if (l_scale_solar) {
      { const int _e14 = n_region;
      for (k = 1; k <= _e14; ++k) {
        { const int _e15 = n_profile;
        for (l = 1; l <= _e15; ++l) {
          solar_base(l, k) = ((solar_top(l, k) * trans_0(l, i, k)) * adjust_solar_ke(l, i));
          s_up(l, i, k) = (source_coeff(l, i, ip_scf_solar_up, k) * solar_top(l, k));
          s_down(l, i, k) = ((((source_coeff(l, i, ip_scf_solar_down, k) - trans_0(l, i, k))) * solar_top(l, k)) + solar_base(l, k));
        } }
      } }
    } else {
      { const int _e16 = n_region;
      for (k = 1; k <= _e16; ++k) {
        { const int _e17 = n_profile;
        for (l = 1; l <= _e17; ++l) {
          solar_base(l, k) = (solar_top(l, k) * trans_0(l, i, k));
          s_up(l, i, k) = (source_coeff(l, i, ip_scf_solar_up, k) * solar_top(l, k));
          s_down(l, i, k) = (source_coeff(l, i, ip_scf_solar_down, k) * solar_top(l, k));
        } }
      } }
    }
    { const int _e18 = n_profile;
    for (l = 1; l <= _e18; ++l) {
      flux_direct(l, i) = ((solar_base(l, ip_region_clear) + solar_base(l, ip_region_strat)) + solar_base(l, ip_region_conv));
    } }
  } }
  if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
    { const int _e19 = n_profile;
    for (l = 1; l <= _e19; ++l) {
      solar_base(l, ip_region_clear) = flux_direct_dir(l, (n_cloud_top - 1));
      solar_base(l, ip_region_strat) = 0.0e+00;
      solar_base(l, ip_region_conv) = 0.0e+00;
    } }
    { const int _e20 = n_layer;
    for (i = n_cloud_top; i <= _e20; ++i) {
      { const int _e21 = n_profile;
      for (l = 1; l <= _e21; ++l) {
        solar_top(l, ip_region_clear) = (((v11(l, (i - 1)) * solar_base(l, ip_region_clear)) + (v12(l, (i - 1)) * solar_base(l, ip_region_strat))) + (v13(l, (i - 1)) * solar_base(l, ip_region_conv)));
        solar_top(l, ip_region_strat) = (((v21(l, (i - 1)) * solar_base(l, ip_region_clear)) + (v22(l, (i - 1)) * solar_base(l, ip_region_strat))) + (v23(l, (i - 1)) * solar_base(l, ip_region_conv)));
        solar_top(l, ip_region_conv) = (((v31(l, (i - 1)) * solar_base(l, ip_region_clear)) + (v32(l, (i - 1)) * solar_base(l, ip_region_strat))) + (v33(l, (i - 1)) * solar_base(l, ip_region_conv)));
      } }
      if (l_scale_solar) {
        { const int _e22 = n_region;
        for (k = 1; k <= _e22; ++k) {
          { const int _e23 = n_profile;
          for (l = 1; l <= _e23; ++l) {
            solar_base(l, k) = ((solar_top(l, k) * trans_0_dir(l, i, k)) * adjust_solar_ke(l, i));
          } }
        } }
      } else {
        { const int _e24 = n_region;
        for (k = 1; k <= _e24; ++k) {
          { const int _e25 = n_profile;
          for (l = 1; l <= _e25; ++l) {
            solar_base(l, k) = (solar_top(l, k) * trans_0_dir(l, i, k));
          } }
        } }
      }
      { const int _e26 = n_profile;
      for (l = 1; l <= _e26; ++l) {
        flux_direct_dir(l, i) = ((solar_base(l, ip_region_clear) + solar_base(l, ip_region_strat)) + solar_base(l, ip_region_conv));
      } }
    } }
    { const int _e27 = n_layer;
    for (i = 0; i <= _e27; ++i) {
      { const int _e28 = n_profile;
      for (l = 1; l <= _e28; ++l) {
        flux_direct(l, i) = flux_direct_dir(l, i);
      } }
    } }
  }
  { const int _e29 = n_region;
  for (k = 1; k <= _e29; ++k) {
    { const int _e30 = n_profile;
    for (l = 1; l <= _e30; ++l) {
      flux_direct_ground(l, k) = solar_base(l, k);
    } }
  } }
  if (control.l_orog) {
    {
      const auto _l40 = fview(flux_direct.sec<1>(RG(1, n_profile, 1), IX(n_layer)));
      const auto _v38 = fview(flux_direct.sec<1>(RG(1, n_profile, 1), IX(n_layer)));
      const auto _v39 = fview(bound.orog_corr.sec<1>(RG(1, n_profile, 1)));
      for (int _i31 = 1; _i31 <= _l40.ext[0]; ++_i31)
        _l40.at(_i31) = (_v38.at(_i31) * _v39.at(_i31));
    }
    { const int _e41 = n_region;
    for (k = 1; k <= _e41; ++k) {
      {
        const auto _l51 = fview(flux_direct_ground.sec<1>(RG(1, n_profile, 1), IX(k)));
        const auto _v49 = fview(flux_direct_ground.sec<1>(RG(1, n_profile, 1), IX(k)));
        const auto _v50 = fview(bound.orog_corr.sec<1>(RG(1, n_profile, 1)));
        for (int _i42 = 1; _i42 <= _l51.ext[0]; ++_i42)
          _l51.at(_i42) = (_v49.at(_i42) * _v50.at(_i42));
      }
      {
        const auto _l62 = fview(s_down.sec<1>(RG(1, n_profile, 1), IX(n_layer), IX(k)));
        const auto _v59 = fview(s_down.sec<1>(RG(1, n_profile, 1), IX(n_layer), IX(k)));
        const auto _v60 = fview(solar_base.sec<1>(RG(1, n_profile, 1), IX(k)));
        const auto _v61 = fview(bound.orog_corr.sec<1>(RG(1, n_profile, 1)));
        for (int _i52 = 1; _i52 <= _l62.ext[0]; ++_i52)
          _l62.at(_i52) = (_v59.at(_i52) + (_v60.at(_i52) * ((_v61.at(_i52) - 1.0))));
      }
    } }
  }
}

}  // namespace lfric::physics
