// solver_homogen_direct (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/solver_homogen_direct.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// solver_homogen_direct (solver_homogen_direct.f90 lines 25-147)
void solver_homogen_direct(int n_profile, int n_layer, double* trans_p, double* reflect_p, double* s_down_p, double* s_up_p, double* diffuse_albedo_p, double* flux_inc_down_p, double* source_ground_p, double* flux_total_p, int nd_profile, int nd_layer) {
  Fa<double, 2> trans(trans_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> reflect(reflect_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_down(s_down_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_up(s_up_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> diffuse_albedo(diffuse_albedo_p, 1, nd_profile);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 1> source_ground(source_ground_p, 1, nd_profile);
  Fa<double, 2> flux_total(flux_total_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SOLVER_HOMOGEN_DIRECT";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] Fal<double, 1> alpha; alpha.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 2> beta; beta.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> gamma; gamma.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> h; h.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 1> s_up_prime; s_up_prime.allocate(1, nd_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = 1; const int _s2 = (-1);
  for (i = (n_layer + 1); _s2 > 0 ? i <= _e1 : i >= _e1; i += _s2) {
    if ((i < (n_layer + 1))) {
      { const int _e3 = n_profile;
      for (l = 1; l <= _e3; ++l) {
        beta(l, i) = (1.0e+00 / ((1.0e+00 - (alpha(l) * reflect(l, i)))));
        gamma(l, i) = (alpha(l) * trans(l, i));
        h(l, i) = (s_up_prime(l) + (alpha(l) * s_down(l, i)));
        alpha(l) = (reflect(l, i) + ((beta(l, i) * gamma(l, i)) * trans(l, i)));
        s_up_prime(l) = (s_up(l, i) + ((beta(l, i) * trans(l, i)) * h(l, i)));
      } }
    } else {
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        alpha(l) = diffuse_albedo(l);
        s_up_prime(l) = source_ground(l);
      } }
    }
  } }
  { const int _e5 = n_layer;
  for (i = 0; i <= _e5; ++i) {
    if ((i > 0)) {
      { const int _e6 = n_profile;
      for (l = 1; l <= _e6; ++l) {
        flux_total(l, ((2 * i) + 1)) = (beta(l, i) * ((h(l, i) + (gamma(l, i) * flux_total(l, (2 * i))))));
        flux_total(l, ((2 * i) + 2)) = ((s_down(l, i) + (trans(l, i) * flux_total(l, (2 * i)))) + (reflect(l, i) * flux_total(l, ((2 * i) + 1))));
      } }
    } else {
      { const int _e7 = n_profile;
      for (l = 1; l <= _e7; ++l) {
        flux_total(l, 2) = flux_inc_down(l);
        flux_total(l, 1) = ((alpha(l) * flux_total(l, 2)) + s_up_prime(l));
      } }
    }
  } }
}

}  // namespace lfric::physics
