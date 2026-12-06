// eval_uplm (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/eval_uplm.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"

namespace lfric::physics {

// eval_uplm (eval_uplm.f90 lines 32-139)
void eval_uplm(int ms, int n_max_order, int n_direction, double* x_p, double* up_lm_p, int nd_direction) {
  using rad_ccf::pi;
  Fa<double, 1> x(x_p, 1, nd_direction);
  Fa<double, 2> up_lm(up_lm_p, 1, nd_direction, 1, ((n_max_order + 1) - ms));
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "EVAL_UPLM";
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double l = uninit_value<double>();
  [[maybe_unused]] double m = uninit_value<double>();
  [[maybe_unused]] double product = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  product = 1.0e+00;
  m = static_cast<double>(ms);
  if ((ms > 0)) {
    { const int _e1 = ms;
    for (j = 1; j <= _e1; ++j) {
      product = (((1.0e+00 - (5.0e-01 / static_cast<double>(j)))) * product);
    } }
    { const int _e2 = n_direction;
    for (k = 1; k <= _e2; ++k) {
      up_lm(k, 1) = (fipow(((-1.0e+00)), ms) * std::sqrt((((fipow(((1.0e+00 - (x(k) * x(k)))), ms) * product) * (((2.0e+00 * m) + 1.0e+00))) / ((4.0e+00 * pi)))));
    } }
  } else {
    { const int _e3 = n_direction;
    for (k = 1; k <= _e3; ++k) {
      up_lm(k, 1) = (1.0e+00 / std::sqrt((4.0e+00 * pi)));
    } }
  }
  if ((ms < n_max_order)) {
    { const int _e4 = n_direction;
    for (k = 1; k <= _e4; ++k) {
      up_lm(k, 2) = ((x(k) * std::sqrt(((2.0e+00 * m) + 3.0e+00))) * up_lm(k, 1));
    } }
  }
  { const int _e5 = n_max_order;
  for (ls = (ms + 2); ls <= _e5; ++ls) {
    l = static_cast<double>(ls);
    { const int _e6 = n_direction;
    for (k = 1; k <= _e6; ++k) {
      up_lm(k, ((ls + 1) - ms)) = (((x(k) * std::sqrt(((((((2.0e+00 * l) - 1.0e+00)) * (((2.0e+00 * l) + 1.0e+00)))) / ((((l + m)) * ((l - m))))))) * up_lm(k, (ls - ms))) - (std::sqrt((((((((2.0e+00 * l) + 1.0e+00)) * (((l - 1.0e+00) - m))) * (((l - 1.0e+00) + m)))) / ((((((2.0e+00 * l) - 3.0e+00)) * ((l + m))) * ((l - m)))))) * up_lm(k, ((ls - 1) - ms))));
    } }
  } }
}

}  // namespace lfric::physics
