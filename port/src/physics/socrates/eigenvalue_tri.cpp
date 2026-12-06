// eigenvalue_tri (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/eigenvalue_tri.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"

namespace lfric::physics {

// eigenvalue_tri (eigenvalue_tri.f90 lines 34-289)
void eigenvalue_tri(int n_matrix, int n_in, double* d_p, double* e_p, double tol, int n_max_iteration, int nd_matrix) {
  using rad_pcf::i_warning;
  using errormessagelength_mod::errormessagelength;
  Fa<double, 2> d(d_p, 1, nd_matrix, 1, n_in);
  Fa<double, 2> e(e_p, 1, nd_matrix, 1, n_in);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "EIGENVALUE_TRI";
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int iteration = uninit_value<int>();
  [[maybe_unused]] Fal<double, 1> shift; shift.allocate(1, n_matrix);
  [[maybe_unused]] Fal<double, 1> d_shift; d_shift.allocate(1, n_matrix);
  [[maybe_unused]] double b = uninit_value<double>();
  [[maybe_unused]] double c = uninit_value<double>();
  [[maybe_unused]] double discr = uninit_value<double>();
  [[maybe_unused]] double kappa_1 = uninit_value<double>();
  [[maybe_unused]] double kappa_2 = uninit_value<double>();
  [[maybe_unused]] double abs_e = uninit_value<double>();
  [[maybe_unused]] Fal<double, 1> sinr; sinr.allocate(1, n_matrix);
  [[maybe_unused]] Fal<double, 1> cosr; cosr.allocate(1, n_matrix);
  [[maybe_unused]] double cosr_temp = uninit_value<double>();
  [[maybe_unused]] double sq = uninit_value<double>();
  [[maybe_unused]] Fal<double, 1> sup_diag; sup_diag.allocate(1, n_matrix);
  [[maybe_unused]] Fal<double, 1> sup_diag_old; sup_diag_old.allocate(1, n_matrix);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] int ierr = uninit_value<int>();
  std::string cmessage(errormessagelength, ' ');
  n = n_in;
  abs_e = 0.0e+00;
  { const int _e1 = n_matrix;
  for (l = 1; l <= _e1; ++l) {
    abs_e = fmax2(abs_e, std::abs(e(l, n)));
  } }
  { while ((((n > 1)) && ((abs_e < tol)))) {
    n = (n - 1);
    { const int _e2 = n_matrix;
    for (l = 1; l <= _e2; ++l) {
      abs_e = fmax2(abs_e, std::abs(e(l, n)));
    } }
  } }
  iteration = 0;
  { const int _e3 = n_matrix;
  for (l = 1; l <= _e3; ++l) {
    shift(l) = 0.0e+00;
  } }
  { while ((((n > 1)) && ((iteration < n_max_iteration)))) {
    iteration = (iteration + 1);
    { const int _e4 = n_matrix;
    for (l = 1; l <= _e4; ++l) {
      b = (d(l, (n - 1)) + d(l, n));
      c = ((d(l, (n - 1)) * d(l, n)) - (e(l, n) * e(l, n)));
      discr = std::sqrt(((b * b) - (4.0e+00 * c)));
      kappa_1 = (0.5e+00 * ((b + fsign(discr, b))));
      kappa_2 = (c / kappa_1);
      if ((std::abs((kappa_1 - d(l, n))) < std::abs((kappa_2 - d(l, n))))) {
        d_shift(l) = kappa_1;
      } else {
        d_shift(l) = kappa_2;
      }
      shift(l) = (shift(l) + d_shift(l));
    } }
    { const int _e5 = n;
    for (j = 1; j <= _e5; ++j) {
      { const int _e6 = n_matrix;
      for (l = 1; l <= _e6; ++l) {
        d(l, j) = (d(l, j) - d_shift(l));
      } }
    } }
    { const int _e7 = n_matrix;
    for (l = 1; l <= _e7; ++l) {
      sup_diag(l) = e(l, 2);
      cosr(l) = 1.0e+00;
      sinr(l) = 0.0e+00;
    } }
    { const int _e8 = n;
    for (j = 2; j <= _e8; ++j) {
      { const int _e9 = n_matrix;
      for (l = 1; l <= _e9; ++l) {
        sq = std::sqrt(((d(l, (j - 1)) * d(l, (j - 1))) + (e(l, j) * e(l, j))));
        e(l, (j - 1)) = (sinr(l) * sq);
        sinr(l) = (e(l, j) / sq);
        cosr_temp = (d(l, (j - 1)) / sq);
        sup_diag_old(l) = sup_diag(l);
        sup_diag(l) = ((cosr_temp * sup_diag(l)) + (sinr(l) * d(l, j)));
        d(l, (j - 1)) = ((cosr(l) * d(l, (j - 1))) + (sinr(l) * sup_diag(l)));
        cosr(l) = cosr_temp;
        d(l, j) = ((-(sinr(l) * sup_diag_old(l))) + (cosr(l) * d(l, j)));
        if ((j < n)) sup_diag(l) = (cosr(l) * e(l, (j + 1)));
      } }
    } }
    { const int _e10 = n_matrix;
    for (l = 1; l <= _e10; ++l) {
      e(l, n) = (sinr(l) * d(l, n));
      d(l, n) = (cosr(l) * d(l, n));
    } }
    abs_e = 0.0e+00;
    { const int _e11 = n_matrix;
    for (l = 1; l <= _e11; ++l) {
      abs_e = fmax2(abs_e, std::abs(e(l, n)));
    } }
    { while ((((n > 1)) && ((abs_e < tol)))) {
      { const int _e12 = n_matrix;
      for (l = 1; l <= _e12; ++l) {
        d(l, n) = (d(l, n) + shift(l));
      } }
      n = (n - 1);
      { const int _e13 = n_matrix;
      for (l = 1; l <= _e13; ++l) {
        abs_e = fmax2(abs_e, std::abs(e(l, n)));
      } }
    } }
  } }
  if ((n > 1)) {
    cmessage = (std::string("*** Warning: Convergence has not occurred while ") + std::string("calculating eigenvalues. The calculation continues."));
    ierr = i_warning;
    throw std::runtime_error("eigenvalue_tri: error exit (ereport): " + ftrim(cmessage));
  } else {
    { const int _e14 = n_matrix;
    for (l = 1; l <= _e14; ++l) {
      d(l, 1) = (d(l, 1) + shift(l));
    } }
  }
}

}  // namespace lfric::physics
