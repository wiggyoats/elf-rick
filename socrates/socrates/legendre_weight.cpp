// legendre_weight (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/legendre_weight.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// legendre_weight (legendre_weight.f90 lines 30-72)
void legendre_weight(double x, int n, double& lpy, double& wt) {
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] double y = uninit_value<double>();
  [[maybe_unused]] double lpy_m2 = uninit_value<double>();
  [[maybe_unused]] double lpy_m1 = uninit_value<double>();
  [[maybe_unused]] double d_lpy = uninit_value<double>();
  lpy_m2 = 1.0;
  lpy_m1 = x;
  { const int _e1 = n;
  for (j = 2; j <= _e1; ++j) {
    y = (((((x * static_cast<double>(((2 * j) - 1))) * lpy_m1) - (static_cast<double>((j - 1)) * lpy_m2))) / static_cast<double>(j));
    lpy_m2 = lpy_m1;
    lpy_m1 = y;
  } }
  lpy = y;
  d_lpy = (-((static_cast<double>(n) * lpy_m2) / (((x * x) - 1.0))));
  wt = (2.0 / fmax2((((static_cast<double>(n) * d_lpy) * lpy_m2)), std::numeric_limits<double>::min()));
}

}  // namespace lfric::physics
