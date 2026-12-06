// spline_evaluate (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/spline_evaluate.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"

namespace lfric::physics {

// spline_evaluate (spline_evaluate.f90 lines 24-99)
void spline_evaluate(int& ierr, int n_data, double* x_p, double* y_p, double* y2_p, double x_point, double& y_point) {
  using rad_pcf::i_err_range;
  Fa<double, 1> x(x_p, 1, n_data);
  Fa<double, 1> y(y_p, 1, n_data);
  Fa<double, 1> y2(y2_p, 1, n_data);
  [[maybe_unused]] int i_low = uninit_value<int>();
  [[maybe_unused]] int i_high = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double delta = uninit_value<double>();
  [[maybe_unused]] double a = uninit_value<double>();
  [[maybe_unused]] double b = uninit_value<double>();
  [[maybe_unused]] double c = uninit_value<double>();
  if ((n_data == 1)) {
    y_point = y(1);
  } else if ((((x_point > x(n_data))) || ((x_point < x(1))))) {
    ierr = i_err_range;
    return;
  } else {
    i_low = 1;
    i_high = n_data;
    { for (;;) {
      if ((((i_high - i_low)) <= 1)) break;
      i = (((i_low + i_high)) / 2);
      if ((x_point > x(i))) {
        i_low = i;
      } else {
        i_high = i;
      }
    } }
    delta = (x(i_high) - x(i_low));
    a = (((x(i_high) - x_point)) / delta);
    b = (((x_point - x(i_low))) / delta);
    c = ((fipow(delta, 2) / 6.0));
    y_point = ((a * ((y(i_low) + (((((a * a) - 1)) * y2(i_low)) * c)))) + (b * ((y(i_high) + (((((b * b) - 1.0)) * y2(i_high)) * c)))));
  }
}

}  // namespace lfric::physics
