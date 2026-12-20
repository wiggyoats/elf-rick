// eig_sys (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/eig_sys.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/eigenvalue_tri.hpp"

namespace lfric::physics {

// eig_sys (eig_sys.f90 lines 36-240)
void eig_sys(int n_profile, int ls_trunc, int ms, int n_red_eigensystem, double* cg_coeff_p, double* sqs_p, double* mu_p, double* eig_vec_p, int nd_profile, int nd_red_eigensystem, int nd_max_order) {
  Fa<double, 1> cg_coeff(cg_coeff_p, 1, ((ls_trunc + 1) - ms));
  Fa<double, 2> sqs(sqs_p, 1, nd_profile, 0, nd_max_order);
  Fa<double, 2> mu(mu_p, 1, nd_profile, 1, nd_red_eigensystem);
  Fa<double, 3> eig_vec(eig_vec_p, 1, nd_profile, 1, (2 * nd_red_eigensystem), 1, nd_red_eigensystem);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "EIG_SYS";
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] int n_max_qr_iteration = uninit_value<int>();
  [[maybe_unused]] double tol = uninit_value<double>();
  [[maybe_unused]] Fal<double, 2> ec; ec.allocate(1, nd_profile, 1, (2 * n_red_eigensystem));
  [[maybe_unused]] Fal<double, 2> e; e.allocate(1, nd_profile, 1, n_red_eigensystem);
  [[maybe_unused]] Fal<double, 1> normalization; normalization.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> c_ratio; c_ratio.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> rescale; rescale.allocate(1, nd_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  tol = (1.0e+02 * std::numeric_limits<double>::epsilon());
  { const int _e1 = ((ls_trunc + 1) - ms);
  for (j = 2; j <= _e1; ++j) {
    ls = ((ms - 1) + j);
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      ec(l, j) = (cg_coeff((j - 1)) / ((sqs(l, ls) * sqs(l, (ls - 1)))));
    } }
  } }
  { const int _e3 = n_profile;
  for (l = 1; l <= _e3; ++l) {
    mu(l, 1) = fipow(ec(l, 2), 2);
  } }
  { const int _e4 = n_red_eigensystem;
  for (j = 2; j <= _e4; ++j) {
    { const int _e5 = n_profile;
    for (l = 1; l <= _e5; ++l) {
      mu(l, j) = (fipow(ec(l, ((2 * j) - 1)), 2) + fipow(ec(l, (2 * j)), 2));
      e(l, j) = (ec(l, ((2 * j) - 2)) * ec(l, ((2 * j) - 1)));
    } }
  } }
  if ((n_red_eigensystem > 1)) {
    n_max_qr_iteration = (ls_trunc + 25);
    eigenvalue_tri(n_profile, n_red_eigensystem, mu.p, e.p, tol, n_max_qr_iteration, nd_profile);
  }
  { const int _e6 = n_red_eigensystem;
  for (k = 1; k <= _e6; ++k) {
    { const int _e7 = n_profile;
    for (l = 1; l <= _e7; ++l) {
      mu(l, k) = std::sqrt(mu(l, k));
      if ((mu(l, k) > 1.0e+00)) {
        c_ratio(l) = (5.0e-01 / mu(l, k));
      } else {
        c_ratio(l) = 1.0e+00;
      }
    } }
    j = (2 * n_red_eigensystem);
    { const int _e8 = n_profile;
    for (l = 1; l <= _e8; ++l) {
      eig_vec(l, j, k) = 1.0e+00;
    } }
    j = (j - 1);
    { const int _e9 = n_profile;
    for (l = 1; l <= _e9; ++l) {
      eig_vec(l, j, k) = ((c_ratio(l) * mu(l, k)) / ec(l, (j + 1)));
    } }
    { while ((j > 1)) {
      j = (j - 1);
      { const int _e10 = n_profile;
      for (l = 1; l <= _e10; ++l) {
        eig_vec(l, j, k) = (((((mu(l, k) * eig_vec(l, (j + 1), k)) - ((c_ratio(l) * ec(l, (j + 2))) * eig_vec(l, (j + 2), k)))) * c_ratio(l)) / ec(l, (j + 1)));
      } }
    } }
    { const int _e11 = n_profile;
    for (l = 1; l <= _e11; ++l) {
      rescale(l) = c_ratio(l);
      eig_vec(l, 1, k) = (eig_vec(l, 1, k) * rescale(l));
      normalization(l) = (eig_vec(l, 1, k) * eig_vec(l, 1, k));
    } }
    { const int _e12 = (2 * n_red_eigensystem);
    for (j = 2; j <= _e12; ++j) {
      { const int _e13 = n_profile;
      for (l = 1; l <= _e13; ++l) {
        rescale(l) = (rescale(l) * c_ratio(l));
        eig_vec(l, j, k) = (eig_vec(l, j, k) * rescale(l));
        normalization(l) = (normalization(l) + (eig_vec(l, j, k) * eig_vec(l, j, k)));
      } }
    } }
    { const int _e14 = n_profile;
    for (l = 1; l <= _e14; ++l) {
      normalization(l) = std::sqrt((1.0e+00 / normalization(l)));
    } }
    { const int _e15 = (2 * n_red_eigensystem);
    for (j = 1; j <= _e15; ++j) {
      { const int _e16 = n_profile;
      for (l = 1; l <= _e16; ++l) {
        eig_vec(l, j, k) = ((eig_vec(l, j, k) * normalization(l)) / sqs(l, ((j + ms) - 1)));
      } }
    } }
  } }
}

}  // namespace lfric::physics
