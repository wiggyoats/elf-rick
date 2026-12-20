// spherical_solar_source (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/spherical_solar_source.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"

namespace lfric::physics {

// spherical_solar_source (spherical_solar_source.f90 lines 26-173)
void spherical_solar_source(strbound& bound, strsphcommon& sph_common, strsphcomp& sph_comp, int n_profile, int n_layer, double* trans_0_p, double* source_coeff_p, lg l_scale_solar, double* adjust_solar_ke_p, double* s_down_p, double* s_up_p, int nd_profile, int nd_layer, int nd_source_coeff) {
  using rad_pcf::ip_scf_solar_up;
  using rad_pcf::ip_scf_solar_down;
  Fa<double, 2> trans_0(trans_0_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 3> source_coeff(source_coeff_p, 1, nd_profile, 1, nd_layer, 1, nd_source_coeff);
  Fa<double, 2> adjust_solar_ke(adjust_solar_ke_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_down(s_down_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_up(s_up_p, 1, nd_profile, 1, nd_layer);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SPHERICAL_SOLAR_SOURCE";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double f_forward = uninit_value<double>();
  [[maybe_unused]] double f_backward = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (l_scale_solar) {
    { const int _e1 = (n_layer + 1);
    for (i = 0; i <= _e1; ++i) {
      { const int _e2 = n_profile;
      for (l = 1; l <= _e2; ++l) {
        sph_comp.flux_direct(l, i) = ((sph_common.flux_inc_direct(l, i) * sph_comp.trans_0(l, i)) * sph_common.adjust_solar_ke(l, i));
      } }
    } }
    { const int _e3 = n_layer;
    for (i = 1; i <= _e3; ++i) {
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        f_forward = (0.5 * ((1.0 + (bound.cos_zen(l, i) * sph_common.path_div(l, i)))));
        f_backward = (0.5 * ((1.0 - (bound.cos_zen(l, i) * sph_common.path_div(l, i)))));
        s_up(l, i) = ((((f_forward * source_coeff(l, i, ip_scf_solar_up)) + (f_backward * source_coeff(l, i, ip_scf_solar_down)))) * sph_comp.flux_direct(l, i));
        s_down(l, i) = ((((f_forward * source_coeff(l, i, ip_scf_solar_down)) + (f_backward * source_coeff(l, i, ip_scf_solar_up)))) * sph_comp.flux_direct(l, i));
        sph_comp.flux_direct_div(l, i) = (sph_comp.flux_direct(l, i) * ((1.0 - (trans_0(l, i) * adjust_solar_ke(l, i)))));
        sph_comp.flux_direct(l, i) = (sph_comp.flux_direct(l, i) * sph_common.path_div(l, i));
      } }
    } }
  } else {
    { const int _e5 = (n_layer + 1);
    for (i = 0; i <= _e5; ++i) {
      { const int _e6 = n_profile;
      for (l = 1; l <= _e6; ++l) {
        sph_comp.flux_direct(l, i) = (sph_common.flux_inc_direct(l, i) * sph_comp.trans_0(l, i));
      } }
    } }
    { const int _e7 = n_layer;
    for (i = 1; i <= _e7; ++i) {
      { const int _e8 = n_profile;
      for (l = 1; l <= _e8; ++l) {
        f_forward = (0.5 * ((1.0 + (bound.cos_zen(l, i) * sph_common.path_div(l, i)))));
        f_backward = (0.5 * ((1.0 - (bound.cos_zen(l, i) * sph_common.path_div(l, i)))));
        s_up(l, i) = ((((f_forward * source_coeff(l, i, ip_scf_solar_up)) + (f_backward * source_coeff(l, i, ip_scf_solar_down)))) * sph_comp.flux_direct(l, i));
        s_down(l, i) = ((((f_forward * source_coeff(l, i, ip_scf_solar_down)) + (f_backward * source_coeff(l, i, ip_scf_solar_up)))) * sph_comp.flux_direct(l, i));
        sph_comp.flux_direct_div(l, i) = (sph_comp.flux_direct(l, i) * ((1.0 - trans_0(l, i))));
        sph_comp.flux_direct(l, i) = (sph_comp.flux_direct(l, i) * sph_common.path_div(l, i));
      } }
    } }
  }
}

}  // namespace lfric::physics
