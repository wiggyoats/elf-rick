// interp1d (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/interp1d.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// interp1d (interp1d.f90 lines 27-67)
double interp1d(double* x_p, double* y_p, double xi, int n) {
  Fa<double, 1> x(x_p, 1, n);
  Fa<double, 1> y(y_p, 1, n);
  [[maybe_unused]] int i = uninit_value<int>();
  double yi = uninit_value<double>();
  if ((xi <= x(1))) {
    yi = y(1);
    return yi;
  } else if ((xi >= x(n))) {
    yi = y(n);
    return yi;
  } else {
    { const int _e1 = n;
    for (i = 2; i <= _e1; ++i) {
      if ((xi <= x(i))) {
        yi = (((((y(i) - y((i - 1)))) / ((x(i) - x((i - 1))))) * ((xi - x((i - 1))))) + y((i - 1)));
        return yi;
      }
    } }
  }
  return yi;
}

}  // namespace lfric::physics
