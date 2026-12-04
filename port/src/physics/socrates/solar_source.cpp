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
    throw std::runtime_error("solar_source: lines 121-123 not ported (not run in the reference cases)");
  }
  if (l_scale_solar) {
    { const int _e2 = n_layer;
    for (i = 1; i <= _e2; ++i) {
      { const int _e3 = n_profile;
      for (l = 1; l <= _e3; ++l) {
        flux_direct(l, i) = ((flux_direct(l, (i - 1)) * trans_0(l, i)) * adjust_solar_ke(l, i));
        s_up(l, i) = (source_coeff(l, i, ip_scf_solar_up) * flux_direct(l, (i - 1)));
        s_down(l, i) = ((((source_coeff(l, i, ip_scf_solar_down) - trans_0(l, i))) * flux_direct(l, (i - 1))) + flux_direct(l, i));
      } }
    } }
    if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
      throw std::runtime_error("solar_source: lines 145-152 not ported (not run in the reference cases)");
    }
  } else {
    throw std::runtime_error("solar_source: lines 157-175 not ported (not run in the reference cases)");
  }
  if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
    throw std::runtime_error("solar_source: lines 182-186 not ported (not run in the reference cases)");
  }
  if (control.l_orog) {
    throw std::runtime_error("solar_source: lines 192-214 not ported (not run in the reference cases)");
  }
}

}  // namespace lfric::physics
