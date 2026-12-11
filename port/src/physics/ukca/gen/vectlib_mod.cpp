// vectlib_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/vectlib_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// cubrt_v (vectlib_mod.f90 lines 359-381)
void cubrt_v(int n, double* x_p, double* y_p) {
  V1<double> x{x_p, 1};
  V1<double> y{y_p, 1};
  [[maybe_unused]] int i = uninit_value<int>();
  { const int _e1 = n;
  for (i = 1; i <= _e1; ++i) {
    y(i) = frpow(x(i), ((1.0 / 3.0)));
  } }
  return;
}

// log_v (vectlib_mod.f90 lines 220-239)
void log_v(int& n, double* x_p, double* y_p) {
  V1<double> x{x_p, 1};
  V1<double> y{y_p, 1};
  [[maybe_unused]] int l_n = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  { const int _e1 = n;
  for (i = 1; i <= _e1; ++i) {
    y(i) = std::log(x(i));
  } }
  return;
}

// exp_v (vectlib_mod.f90 lines 74-88)
void exp_v(int& n, double* x_p, double* y_p) {
  V1<double> x{x_p, 1};
  V1<double> y{y_p, 1};
  [[maybe_unused]] int l_n = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  { const int _e1 = n;
  for (i = 1; i <= _e1; ++i) {
    y(i) = std::exp(x(i));
  } }
  return;
}

// oneover_v (vectlib_mod.f90 lines 188-201)
void oneover_v(int& n, double* x_p, double* y_p) {
  V1<double> x{x_p, 1};
  V1<double> y{y_p, 1};
  [[maybe_unused]] int l_n = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  { const int _e1 = n;
  for (i = 1; i <= _e1; ++i) {
    y(i) = (1 / x(i));
  } }
  return;
}

// powr_v (vectlib_mod.f90 lines 108-121)
void powr_v(int& n, double* x_p, double& power, double* z_p) {
  V1<double> x{x_p, 1};
  V1<double> z{z_p, 1};
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] A1<double> y(1, n);
  [[maybe_unused]] int l_n = uninit_value<int>();
  { const int _e1 = n;
  for (i = 1; i <= _e1; ++i) {
    z(i) = frpow(x(i), power);
  } }
  return;
}

}  // namespace lfric::physics::uk
