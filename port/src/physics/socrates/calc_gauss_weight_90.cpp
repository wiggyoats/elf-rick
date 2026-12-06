// calc_gauss_weight_90 (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/calc_gauss_weight_90.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/legendre_weight.hpp"

namespace lfric::physics {

// calc_gauss_weight_90 (calc_gauss_weight_90.f90 lines 38-180)
void calc_gauss_weight_90(int& ierr, int n, double* root_p, double* weight_p) {
  using rad_pcf::i_err_fatal;
  using errormessagelength_mod::errormessagelength;
  Fa<double, 1> root(root_p, 1, n);
  Fa<double, 1> weight(weight_p, 1, n);
  constexpr int np_gauss_maxit = 100;
  const std::string routinename = "CALC_GAUSS_WEIGHT_90";
  [[maybe_unused]] int order = uninit_value<int>();
  [[maybe_unused]] int n_iteration = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] Fal<double, 1> bracket; bracket.allocate(1, (n + 1));
  [[maybe_unused]] double xl = uninit_value<double>();
  [[maybe_unused]] double xh = uninit_value<double>();
  [[maybe_unused]] double yl = uninit_value<double>();
  [[maybe_unused]] double yh = uninit_value<double>();
  [[maybe_unused]] double x = uninit_value<double>();
  [[maybe_unused]] double y = uninit_value<double>();
  [[maybe_unused]] double temp = uninit_value<double>();
  [[maybe_unused]] double shift = uninit_value<double>();
  [[maybe_unused]] double wt = uninit_value<double>();
  [[maybe_unused]] double sum_weight = uninit_value<double>();
  [[maybe_unused]] double tol_zero = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  tol_zero = (1.6e+01 * std::numeric_limits<double>::epsilon());
  order = 1;
  root(1) = 0.0;
  weight(1) = 2.0;
  { const int _e1 = n;
  for (order = 2; order <= _e1; ++order) {
    bracket(1) = ((-1.0) + tol_zero);
    {
      const auto _l10 = fview(bracket.sec<1>(RG(2, order, 1)));
      const auto _v9 = fview(root.sec<1>(RG(1, (order - 1), 1)));
      for (int _i2 = 1; _i2 <= _l10.ext[0]; ++_i2)
        _l10.at(_i2) = _v9.at(_i2);
    }
    bracket((order + 1)) = (1.0 - tol_zero);
    { const int _e11 = order;
    for (i = 1; i <= _e11; ++i) {
      xl = bracket(i);
      legendre_weight(xl, order, yl, wt);
      xh = bracket((i + 1));
      legendre_weight(xh, order, yh, wt);
      if (((yl * yh) > 0.0)) {
        cmessage = "Root not bracketted.";
        ierr = i_err_fatal;
        throw std::runtime_error("calc_gauss_weight_90: error exit (ereport): " + ftrim(cmessage));
      }
      if ((yl > 0.0)) {
        temp = xh;
        xh = xl;
        xl = temp;
        temp = yh;
        yh = yl;
        yl = temp;
      }
      n_iteration = 0;
      shift = std::abs((xh - xl));
      y = yl;
      { while ((((shift > tol_zero)) && ((std::abs(y) > std::numeric_limits<double>::epsilon())))) {
        n_iteration = (n_iteration + 1);
        if ((n_iteration < np_gauss_maxit)) {
          x = (xl - ((yl * ((xh - xl))) / ((yh - yl))));
          legendre_weight(x, order, y, wt);
          if ((y < 0.0)) {
            shift = std::abs((x - xl));
            xl = x;
            yl = y;
          } else {
            shift = std::abs((xh - x));
            xh = x;
            yh = y;
          }
        } else {
          cmessage = (std::string("Too many interations in ") + std::string("calculating Legendre functions"));
          ierr = i_err_fatal;
          throw std::runtime_error("calc_gauss_weight_90: error exit (ereport): " + ftrim(cmessage));
        }
      } }
      root(i) = x;
      weight(i) = wt;
    } }
  } }
  sum_weight = [&]() { const auto _v19 = fview(weight.sec<1>(RG(1, n, 1))); double _acc = double(0); for (int _i12 = 1; _i12 <= _v19.ext[0]; ++_i12) { _acc = _acc + (_v19.at(_i12)); } return _acc; }();
  if ((std::abs((sum_weight - 2.0)) > (1.0e+04 * std::numeric_limits<double>::epsilon()))) {
    cmessage = "Gaussian weights do not sum correctly.";
    ierr = i_err_fatal;
    throw std::runtime_error("calc_gauss_weight_90: error exit (ereport): " + ftrim(cmessage));
  }
}

}  // namespace lfric::physics
