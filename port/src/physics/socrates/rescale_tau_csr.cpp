// rescale_tau_csr (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/rescale_tau_csr.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// rescale_tau_csr (rescale_tau_csr.f90 lines 29-85)
void rescale_tau_csr(int n_profile, int i_layer_first, int i_layer_last, double* forward_scatter_p, double* tau_p, double* tau_dir_p, double* omega_p, int nd_profile, int nd_layer, int id_1) {
  Fa<double, 2> forward_scatter(forward_scatter_p, 1, nd_profile, id_1, nd_layer);
  Fa<double, 2> tau(tau_p, 1, nd_profile, id_1, nd_layer);
  Fa<double, 2> tau_dir(tau_dir_p, 1, nd_profile, id_1, nd_layer);
  Fa<double, 2> omega(omega_p, 1, nd_profile, id_1, nd_layer);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  { const int _e1 = i_layer_last;
  for (i = i_layer_first; i <= _e1; ++i) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      tau_dir(l, i) = (tau(l, i) * ((1.0e+00 - (omega(l, i) * forward_scatter(l, i)))));
    } }
  } }
}

}  // namespace lfric::physics
