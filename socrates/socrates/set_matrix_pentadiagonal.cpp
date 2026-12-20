// set_matrix_pentadiagonal (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/set_matrix_pentadiagonal.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// set_matrix_pentadiagonal (set_matrix_pentadiagonal.f90 lines 25-137)
void set_matrix_pentadiagonal(int n_profile, int n_layer, double* trans_p, double* reflect_p, double* s_down_p, double* s_up_p, double* diffuse_albedo_p, double* flux_inc_down_p, double* source_ground_p, double* a5_p, double* b_p, int nd_profile, int nd_layer) {
  Fa<double, 2> trans(trans_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> reflect(reflect_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_down(s_down_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_up(s_up_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> diffuse_albedo(diffuse_albedo_p, 1, nd_profile);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 1> source_ground(source_ground_p, 1, nd_profile);
  Fa<double, 3> a5(a5_p, 1, nd_profile, 1, 5, 1, ((2 * nd_layer) + 2));
  Fa<double, 2> b(b_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SET_MATRIX_PENTADIAGONAL";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_profile;
  for (l = 1; l <= _e1; ++l) {
    a5(l, 4, 2) = 0.0e+00;
    a5(l, 3, 2) = 1.0e+00;
    a5(l, 2, 2) = 0.0e+00;
    a5(l, 1, 2) = 0.0e+00;
    b(l, 2) = flux_inc_down(l);
  } }
  { const int _e2 = n_layer;
  for (i = 1; i <= _e2; ++i) {
    { const int _e3 = n_profile;
    for (l = 1; l <= _e3; ++l) {
      a5(l, 5, ((2 * i) - 1)) = 0.0e+00;
      a5(l, 4, ((2 * i) - 1)) = 0.0e+00;
      a5(l, 3, ((2 * i) - 1)) = (-1.0e+00);
      a5(l, 2, ((2 * i) - 1)) = reflect(l, i);
      a5(l, 1, ((2 * i) - 1)) = trans(l, i);
      b(l, ((2 * i) - 1)) = (-s_up(l, i));
      a5(l, 5, ((2 * i) + 2)) = trans(l, i);
      a5(l, 4, ((2 * i) + 2)) = reflect(l, i);
      a5(l, 3, ((2 * i) + 2)) = (-1.0e+00);
      a5(l, 2, ((2 * i) + 2)) = 0.0e+00;
      a5(l, 1, ((2 * i) + 2)) = 0.0e+00;
      b(l, ((2 * i) + 2)) = (-s_down(l, i));
    } }
  } }
  { const int _e4 = n_profile;
  for (l = 1; l <= _e4; ++l) {
    a5(l, 5, ((2 * n_layer) + 1)) = 0.0e+00;
    a5(l, 4, ((2 * n_layer) + 1)) = 0.0e+00;
    a5(l, 3, ((2 * n_layer) + 1)) = 1.0e+00;
    a5(l, 2, ((2 * n_layer) + 1)) = (-diffuse_albedo(l));
    b(l, ((2 * n_layer) + 1)) = source_ground(l);
  } }
}

}  // namespace lfric::physics
