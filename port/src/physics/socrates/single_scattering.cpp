// single_scattering (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/single_scattering.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"

namespace lfric::physics {

// single_scattering (single_scattering.f90 lines 30-180)
void single_scattering(int i_scatter_method_band, int n_profile, int i_first_layer, int i_last_layer, double* d_mass_p, double* k_grey_tot_p, double* k_ext_scat_p, double* k_gas_abs_p, double* tau_p, double* omega_p, int nd_profile, int nd_layer, int id_lt, int id_lb) {
  using rad_pcf::ip_no_scatter_abs;
  using rad_pcf::ip_no_scatter_ext;
  using rad_pcf::ip_scatter_approx;
  using rad_pcf::ip_scatter_full;
  Fa<double, 2> d_mass(d_mass_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> k_grey_tot(k_grey_tot_p, 1, nd_profile, id_lt, id_lb);
  Fa<double, 2> k_ext_scat(k_ext_scat_p, 1, nd_profile, id_lt, id_lb);
  Fa<double, 2> k_gas_abs(k_gas_abs_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> tau(tau_p, 1, nd_profile, id_lt, id_lb);
  Fa<double, 2> omega(omega_p, 1, nd_profile, id_lt, id_lb);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SINGLE_SCATTERING";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double k_total = uninit_value<double>();
  [[maybe_unused]] double eps_r = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  eps_r = std::numeric_limits<double>::epsilon();
  if ((((i_scatter_method_band == ip_scatter_full)) || ((i_scatter_method_band == ip_scatter_approx)))) {
    { const int _e1 = i_last_layer;
    for (i = i_first_layer; i <= _e1; ++i) {
      { const int _e2 = n_profile;
      for (l = 1; l <= _e2; ++l) {
        k_total = (k_grey_tot(l, i) + k_gas_abs(l, i));
        tau(l, i) = (k_total * d_mass(l, i));
        omega(l, i) = (k_ext_scat(l, i) / ((k_total + std::numeric_limits<double>::min())));
        omega(l, i) = fmin2(omega(l, i), (1.0e+00 - (3.2e+01 * eps_r)));
      } }
    } }
  } else if ((i_scatter_method_band == ip_no_scatter_abs)) {
    { const int _e3 = i_last_layer;
    for (i = i_first_layer; i <= _e3; ++i) {
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        tau(l, i) = ((((k_grey_tot(l, i) + k_gas_abs(l, i)) - k_ext_scat(l, i))) * d_mass(l, i));
        omega(l, i) = 0.0e+00;
      } }
    } }
  } else if ((i_scatter_method_band == ip_no_scatter_ext)) {
    { const int _e5 = i_last_layer;
    for (i = i_first_layer; i <= _e5; ++i) {
      { const int _e6 = n_profile;
      for (l = 1; l <= _e6; ++l) {
        tau(l, i) = (((k_grey_tot(l, i) + k_gas_abs(l, i))) * d_mass(l, i));
        omega(l, i) = 0.0e+00;
      } }
    } }
  }
}

}  // namespace lfric::physics
