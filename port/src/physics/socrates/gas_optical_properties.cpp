// gas_optical_properties (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/gas_optical_properties.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// gas_optical_properties (gas_optical_properties.f90 lines 28-111)
void gas_optical_properties(int n_profile, int n_layer, int n_abs, int n_k_term_inner, int* i_abs_pointer_p, double* k_layer_p, double* k_gas_abs_p, int nd_profile, int nd_layer, int nd_abs, int nd_k_term_inner) {
  Fa<int, 1> i_abs_pointer(i_abs_pointer_p, 1, nd_abs);
  Fa<double, 4> k_layer(k_layer_p, 1, nd_profile, 1, nd_layer, 1, nd_abs, 1, nd_k_term_inner);
  Fa<double, 3> k_gas_abs(k_gas_abs_p, 1, nd_profile, 1, nd_layer, 1, nd_k_term_inner);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "GAS_OPTICAL_PROPERTIES";
  [[maybe_unused]] int i_abs = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k_inner = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_k_term_inner;
  for (k_inner = 1; k_inner <= _e1; ++k_inner) {
    { const int _e2 = n_layer;
    for (j = 1; j <= _e2; ++j) {
      { const int _e3 = n_profile;
      for (l = 1; l <= _e3; ++l) {
        i_abs = i_abs_pointer(1);
        k_gas_abs(l, j, k_inner) = k_layer(l, j, i_abs, k_inner);
        { const int _e4 = n_abs;
        for (i = 2; i <= _e4; ++i) {
          i_abs = i_abs_pointer(i);
          k_gas_abs(l, j, k_inner) = (k_gas_abs(l, j, k_inner) + k_layer(l, j, i_abs, k_inner));
        } }
      } }
    } }
  } }
}

}  // namespace lfric::physics
