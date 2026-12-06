// solar_source (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/solar_source.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"

namespace lfric::physics {

// solar_source (solar_source.f90 lines 25-220)
void solar_source(strctrl& control, strbound& bound, int n_profile, int n_layer, double* flux_inc_direct_p, double* trans_0_dir_p, double* trans_0_p, double* source_coeff_p, lg l_scale_solar, double* adjust_solar_ke_p, double* flux_direct_p, double* s_down_p, double* s_up_p, int nd_profile, int nd_layer, int nd_source_coeff) {
  using rad_pcf::ip_direct_csr_scaling;
  using rad_pcf::ip_direct_noscaling;
  using rad_pcf::ip_scf_solar_down;
  using rad_pcf::ip_scf_solar_up;
  Fa<double, 1> flux_inc_direct(flux_inc_direct_p, 1, nd_profile);
  Fa<double, 2> trans_0_dir(trans_0_dir_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> trans_0(trans_0_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 3> source_coeff(source_coeff_p, 1, nd_profile, 1, nd_layer, 1, nd_source_coeff);
  Fa<double, 2> adjust_solar_ke(adjust_solar_ke_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> flux_direct(flux_direct_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 2> s_down(s_down_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_up(s_up_p, 1, nd_profile, 1, nd_layer);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SOLAR_SOURCE";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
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
    { const int _e3 = n_layer;
    for (i = 1; i <= _e3; ++i) {
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        flux_direct(l, i) = ((flux_direct(l, (i - 1)) * trans_0(l, i)) * adjust_solar_ke(l, i));
        s_up(l, i) = (source_coeff(l, i, ip_scf_solar_up) * flux_direct(l, (i - 1)));
        s_down(l, i) = ((((source_coeff(l, i, ip_scf_solar_down) - trans_0(l, i))) * flux_direct(l, (i - 1))) + flux_direct(l, i));
      } }
    } }
    if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
      { const int _e5 = n_layer;
      for (i = 1; i <= _e5; ++i) {
        { const int _e6 = n_profile;
        for (l = 1; l <= _e6; ++l) {
          flux_direct_dir(l, i) = ((flux_direct_dir(l, (i - 1)) * trans_0_dir(l, i)) * adjust_solar_ke(l, i));
        } }
      } }
    }
  } else {
    { const int _e7 = n_layer;
    for (i = 1; i <= _e7; ++i) {
      { const int _e8 = n_profile;
      for (l = 1; l <= _e8; ++l) {
        flux_direct(l, i) = (flux_direct(l, (i - 1)) * trans_0(l, i));
        s_up(l, i) = (source_coeff(l, i, ip_scf_solar_up) * flux_direct(l, (i - 1)));
        s_down(l, i) = (source_coeff(l, i, ip_scf_solar_down) * flux_direct(l, (i - 1)));
      } }
    } }
    if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
      { const int _e9 = n_layer;
      for (i = 1; i <= _e9; ++i) {
        { const int _e10 = n_profile;
        for (l = 1; l <= _e10; ++l) {
          flux_direct_dir(l, i) = (flux_direct_dir(l, (i - 1)) * trans_0_dir(l, i));
        } }
      } }
    }
  }
  if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
    { const int _e11 = n_layer;
    for (i = 0; i <= _e11; ++i) {
      { const int _e12 = n_profile;
      for (l = 1; l <= _e12; ++l) {
        flux_direct(l, i) = flux_direct_dir(l, i);
      } }
    } }
  }
  if (control.l_orog) {
    if (control.l_orog_fix) {
      {
        const auto _l23 = fview(s_down.sec<1>(RG(1, n_profile, 1), IX(n_layer)));
        const auto _v20 = fview(s_down.sec<1>(RG(1, n_profile, 1), IX(n_layer)));
        const auto _v21 = fview(flux_direct.sec<1>(RG(1, n_profile, 1), IX(n_layer)));
        const auto _v22 = fview(bound.orog_corr.sec<1>(RG(1, n_profile, 1)));
        for (int _i13 = 1; _i13 <= _l23.ext[0]; ++_i13)
          _l23.at(_i13) = (_v20.at(_i13) + (_v21.at(_i13) * ((_v22.at(_i13) - 1.0))));
      }
      {
        const auto _l33 = fview(flux_direct.sec<1>(RG(1, n_profile, 1), IX(n_layer)));
        const auto _v31 = fview(flux_direct.sec<1>(RG(1, n_profile, 1), IX(n_layer)));
        const auto _v32 = fview(bound.orog_corr.sec<1>(RG(1, n_profile, 1)));
        for (int _i24 = 1; _i24 <= _l33.ext[0]; ++_i24)
          _l33.at(_i24) = (_v31.at(_i24) * _v32.at(_i24));
      }
    } else {
      {
        const auto _l43 = fview(flux_direct.sec<1>(RG(1, n_profile, 1), IX(n_layer)));
        const auto _v41 = fview(flux_direct.sec<1>(RG(1, n_profile, 1), IX(n_layer)));
        const auto _v42 = fview(bound.orog_corr.sec<1>(RG(1, n_profile, 1)));
        for (int _i34 = 1; _i34 <= _l43.ext[0]; ++_i34)
          _l43.at(_i34) = (_v41.at(_i34) * _v42.at(_i34));
      }
      {
        const auto _l54 = fview(s_down.sec<1>(RG(1, n_profile, 1), IX(n_layer)));
        const auto _v51 = fview(s_down.sec<1>(RG(1, n_profile, 1), IX(n_layer)));
        const auto _v52 = fview(flux_direct.sec<1>(RG(1, n_profile, 1), IX(n_layer)));
        const auto _v53 = fview(bound.orog_corr.sec<1>(RG(1, n_profile, 1)));
        for (int _i44 = 1; _i44 <= _l54.ext[0]; ++_i44)
          _l54.at(_i44) = (_v51.at(_i44) + (_v52.at(_i44) * ((_v53.at(_i44) - 1.0))));
      }
    }
  }
}

}  // namespace lfric::physics
