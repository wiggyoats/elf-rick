// spline_fit (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/spline_fit.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// spline_fit (spline_fit.f90 lines 28-82)
void spline_fit(int n_data, double* x_p, double* y_p, double* y2_p) {
  Fa<double, 1> x(x_p, 1, n_data);
  Fa<double, 1> y(y_p, 1, n_data);
  Fa<double, 1> y2(y2_p, 1, n_data);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double sigma = uninit_value<double>();
  [[maybe_unused]] double rho = uninit_value<double>();
  [[maybe_unused]] Fal<double, 1> u; u.allocate(1, n_data);
  if ((n_data == 1)) return;
  y2(1) = 0.0;
  u(1) = 0.0;
  { const int _e1 = (n_data - 1);
  for (i = 2; i <= _e1; ++i) {
    sigma = (((x(i) - x((i - 1)))) / ((x((i + 1)) - x((i - 1)))));
    rho = ((sigma * y2((i - 1))) + 2.0);
    y2(i) = (((sigma - 1.0)) / rho);
    u(i) = (((((6.0 * (((((y((i + 1)) - y(i))) / ((x((i + 1)) - x(i)))) - (((y(i) - y((i - 1)))) / ((x(i) - x((i - 1)))))))) / ((x((i + 1)) - x((i - 1))))) - (sigma * u((i - 1))))) / rho);
  } }
  y2(n_data) = 0.0;
  { const int _e2 = 1; const int _s3 = (-1);
  for (i = (n_data - 1); _s3 > 0 ? i <= _e2 : i >= _e2; i += _s3) {
    y2(i) = ((y2(i) * y2((i + 1))) + u(i));
  } }
}

}  // namespace lfric::physics
