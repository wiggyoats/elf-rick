// vectlib_mod (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/vectlib_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// rtor_v (vectlib_mod.f90 lines 142-161)
void rtor_v(int n, double* x_p, double* y_p, double* z_p) {
  Fa<double, 1> x(x_p, 1, n);
  Fa<double, 1> y(y_p, 1, n);
  Fa<double, 1> z(z_p, 1, n);
  [[maybe_unused]] int l_n = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  { const int _e1 = n;
  for (i = 1; i <= _e1; ++i) {
    z(i) = frpow(x(i), y(i));
  } }
  return;
}

// exp_v (vectlib_mod.f90 lines 74-88)
void exp_v(int n, double* x_p, double* y_p) {
  Fa<double, 1> x(x_p, 1, n);
  Fa<double, 1> y(y_p, 1, n);
  [[maybe_unused]] int l_n = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  { const int _e1 = n;
  for (i = 1; i <= _e1; ++i) {
    y(i) = std::exp(x(i));
  } }
  return;
}

// sqrt_v (vectlib_mod.f90 lines 165-184)
void sqrt_v(int n, double* x_p, double* y_p) {
  Fa<double, 1> x(x_p, 1, n);
  Fa<double, 1> y(y_p, 1, n);
  [[maybe_unused]] int l_n = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  { const int _e1 = n;
  for (i = 1; i <= _e1; ++i) {
    y(i) = std::sqrt(x(i));
  } }
  return;
}

}  // namespace lfric::physics
