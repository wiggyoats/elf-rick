// rescale_tau_omega (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/rescale_tau_omega.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// rescale_tau_omega (rescale_tau_omega.f90 lines 28-96)
void rescale_tau_omega(int n_profile, int i_layer_first, int i_layer_last, double* tau_p, double* omega_p, double* forward_scatter_p, int nd_profile, int nd_layer, int id_1) {
  Fa<double, 2> tau(tau_p, 1, nd_profile, id_1, nd_layer);
  Fa<double, 2> omega(omega_p, 1, nd_profile, id_1, nd_layer);
  Fa<double, 2> forward_scatter(forward_scatter_p, 1, nd_profile, id_1, nd_layer);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "RESCALE_TAU_OMEGA";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = i_layer_last;
  for (i = i_layer_first; i <= _e1; ++i) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      tau(l, i) = (tau(l, i) * ((1.0e+00 - (omega(l, i) * forward_scatter(l, i)))));
      omega(l, i) = ((omega(l, i) * ((1.0e+00 - forward_scatter(l, i)))) / ((1.0e+00 - (omega(l, i) * forward_scatter(l, i)))));
    } }
  } }
}

}  // namespace lfric::physics
