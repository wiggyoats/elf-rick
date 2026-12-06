// two_coeff_fast_lw (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/two_coeff_fast_lw.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/vectlib_mod.hpp"

namespace lfric::physics {

// two_coeff_fast_lw (two_coeff_fast_lw.f90 lines 34-170)
void two_coeff_fast_lw(int n_profile, int i_layer_first, int i_layer_last, lg l_ir_source_quad, double* tau_p, double* trans_p, double* source_coeff_p, int nd_profile, int nd_layer, int id_lt, int id_lb, int nd_source_coeff) {
  using rad_pcf::ip_scf_ir_1d;
  using rad_pcf::ip_scf_ir_2d;
  Fa<double, 2> tau(tau_p, 1, nd_profile, id_lt, id_lb);
  Fa<double, 2> trans(trans_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 3> source_coeff(source_coeff_p, 1, nd_profile, 1, nd_layer, 1, nd_source_coeff);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "TWO_COEFF_FAST_LW";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int n_in = uninit_value<int>();
  [[maybe_unused]] double sq_eps_r = uninit_value<double>();
  [[maybe_unused]] double tol = uninit_value<double>();
  [[maybe_unused]] Fal<double, 2> trans_in; trans_in.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  sq_eps_r = std::sqrt(std::numeric_limits<double>::epsilon());
  tol = std::sqrt(sq_eps_r);
  { const int _e1 = i_layer_last;
  for (i = i_layer_first; i <= _e1; ++i) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      trans_in(l, i) = (-(1.66e+00 * tau(l, i)));
    } }
    { const int _e3 = nd_profile;
    for (l = (n_profile + 1); l <= _e3; ++l) {
      trans_in(l, i) = 0.0e+00;
    } }
  } }
  n_in = (nd_profile * (((i_layer_last - i_layer_first) + 1)));
  exp_v(n_in, &trans_in(1, i_layer_first), &trans(1, i_layer_first));
  { const int _e4 = i_layer_last;
  for (i = i_layer_first; i <= _e4; ++i) {
    { const int _e5 = n_profile;
    for (l = 1; l <= _e5; ++l) {
      source_coeff(l, i, ip_scf_ir_1d) = ((((1.0e+00 - trans(l, i)) + sq_eps_r)) / (((1.66e+00 * tau(l, i)) + sq_eps_r)));
    } }
  } }
  if (l_ir_source_quad) {
    { const int _e6 = i_layer_last;
    for (i = i_layer_first; i <= _e6; ++i) {
      { const int _e7 = n_profile;
      for (l = 1; l <= _e7; ++l) {
        if ((tau(l, i) > tol)) {
          source_coeff(l, i, ip_scf_ir_2d) = (-((((1.0e+00 + trans(l, i)) - (2.0e+00 * source_coeff(l, i, ip_scf_ir_1d)))) / (((1.66e+00 * tau(l, i)) + sq_eps_r))));
        } else {
          source_coeff(l, i, ip_scf_ir_2d) = (-(((((1.0e+00 + trans(l, i)) - 2.0e+00) + (1.66e+00 * tau(l, i)))) / (((1.66e+00 * tau(l, i)) + sq_eps_r))));
        }
      } }
    } }
  }
}

}  // namespace lfric::physics
