// mym_errfunc (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/mym_errfunc.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"

namespace lfric::physics::hoc {

// mym_errfunc (mym_errfunc.f90 lines 39-123)
void mym_errfunc(int nn, double* x_p, double* y_p) {
  using conversions_mod::pi;
  V1<double> x{x_p, 1};
  V1<double> y{y_p, 1};
  const double erfmax = 1.0;
  const double argmax = 100.0;
  const double factor = (2.0 / std::sqrt(pi));
  const double c01 = (factor * 1.0);
  const double c03 = ((factor * 1.0) / 3.0);
  const double c05 = ((factor * 1.0) / 10.0);
  const double c07 = ((factor * 1.0) / 42.0);
  const double c09 = ((factor * 1.0) / 216.0);
  const double c11 = ((factor * 1.0) / 1320.0);
  const double c13 = ((factor * 1.0) / 9360.0);
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "MYM_ERRFUNC";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double x01 = uninit_value<double>();
  [[maybe_unused]] double x02 = uninit_value<double>();
  [[maybe_unused]] double x04 = uninit_value<double>();
  [[maybe_unused]] double x06 = uninit_value<double>();
  [[maybe_unused]] double x08 = uninit_value<double>();
  [[maybe_unused]] double x10 = uninit_value<double>();
  [[maybe_unused]] double x12 = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = nn;
  for (i = 1; i <= _e1; ++i) {
    x01 = fmax2(fmin2(x(i), argmax), (-argmax));
    x02 = (x01 * x01);
    x04 = (x02 * x02);
    x06 = (x04 * x02);
    x08 = (x06 * x02);
    x10 = (x08 * x02);
    x12 = (x10 * x02);
    y(i) = (x01 * (((((((c01 - (c03 * x02)) + (c05 * x04)) - (c07 * x06)) + (c09 * x08)) - (c11 * x10)) + (c13 * x12))));
    if ((x01 > 0)) {
      y(i) = fmin2(y(i), erfmax);
    } else {
      y(i) = fmax2(y(i), (-erfmax));
    }
  } }
  return;
}

}  // namespace lfric::physics::hoc
