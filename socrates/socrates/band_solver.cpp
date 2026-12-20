// band_solver (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/band_solver.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// band_solver (band_solver.f90 lines 30-160)
void band_solver(int n_matrix, int n_equation, int iu, int il, double* a_p, double* b_p, double* x_p, double* rho_p, int nd_matrix, int nd_diagonal, int nd_equation) {
  Fa<double, 3> a(a_p, 1, nd_matrix, 1, nd_diagonal, 1, nd_equation);
  Fa<double, 2> b(b_p, 1, nd_matrix, 1, nd_equation);
  Fa<double, 2> x(x_p, 1, nd_matrix, 1, nd_equation);
  Fa<double, 1> rho(rho_p, 1, nd_matrix);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "BAND_SOLVER";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int iu1 = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  iu1 = (iu + 1);
  { const int _e1 = 2; const int _s2 = (-1);
  for (i = n_equation; _s2 > 0 ? i <= _e1 : i >= _e1; i += _s2) {
    { const int _e3 = std::min<int>(iu, (i - 1));
    for (j = 1; j <= _e3; ++j) {
      { const int _e4 = n_matrix;
      for (l = 1; l <= _e4; ++l) {
        rho(l) = (a(l, (iu1 - j), (i - j)) / a(l, iu1, i));
        b(l, (i - j)) = (b(l, (i - j)) - (rho(l) * b(l, i)));
      } }
      { const int _e5 = std::min<int>(il, (i - 1));
      for (k = 1; k <= _e5; ++k) {
        { const int _e6 = n_matrix;
        for (l = 1; l <= _e6; ++l) {
          a(l, ((iu1 + k) - j), (i - j)) = (a(l, ((iu1 + k) - j), (i - j)) - (rho(l) * a(l, (iu1 + k), i)));
        } }
      } }
    } }
  } }
  if ((((iu == 2)) && ((il == 2)))) {
    { const int _e7 = n_matrix;
    for (l = 1; l <= _e7; ++l) {
      x(l, 1) = (b(l, 1) / a(l, 3, 1));
    } }
    { const int _e8 = n_matrix;
    for (l = 1; l <= _e8; ++l) {
      x(l, 2) = (((b(l, 2) - (a(l, 4, 2) * x(l, 1)))) / a(l, 3, 2));
    } }
    { const int _e9 = n_equation;
    for (i = 3; i <= _e9; ++i) {
      { const int _e10 = n_matrix;
      for (l = 1; l <= _e10; ++l) {
        x(l, i) = ((((b(l, i) - (a(l, 4, i) * x(l, (i - 1)))) - (a(l, 5, i) * x(l, (i - 2))))) / a(l, 3, i));
      } }
    } }
  } else {
    { const int _e11 = n_equation;
    for (i = 1; i <= _e11; ++i) {
      { const int _e12 = n_matrix;
      for (l = 1; l <= _e12; ++l) {
        x(l, i) = b(l, i);
      } }
      { const int _e13 = std::min<int>(il, (i - 1));
      for (k = 1; k <= _e13; ++k) {
        { const int _e14 = n_matrix;
        for (l = 1; l <= _e14; ++l) {
          x(l, i) = (x(l, i) - (a(l, (iu1 + k), i) * x(l, (i - k))));
        } }
      } }
      { const int _e15 = n_matrix;
      for (l = 1; l <= _e15; ++l) {
        x(l, i) = (x(l, i) / a(l, iu1, i));
      } }
    } }
  }
}

}  // namespace lfric::physics
