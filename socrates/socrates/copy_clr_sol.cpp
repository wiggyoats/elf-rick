// copy_clr_sol (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/copy_clr_sol.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// copy_clr_sol (copy_clr_sol.f90 lines 32-146)
void copy_clr_sol(int n_profile, int n_layer, int n_cloud_top, int n_direction, lg l_rescale, double* forward_scatter_clr_p, double* phase_fnc_solar_clr_p, double* forward_scatter_p, double* phase_fnc_solar_p, double* forward_scatter_clr_f_p, double* phase_fnc_solar_clr_f_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_direction) {
  Fa<double, 2> forward_scatter_clr(forward_scatter_clr_p, 1, nd_profile, 1, nd_layer_clr);
  Fa<double, 3> phase_fnc_solar_clr(phase_fnc_solar_clr_p, 1, nd_profile, 1, nd_layer_clr, 1, nd_direction);
  Fa<double, 2> forward_scatter(forward_scatter_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 3> phase_fnc_solar(phase_fnc_solar_p, 1, nd_profile, id_ct, nd_layer, 1, nd_direction);
  Fa<double, 2> forward_scatter_clr_f(forward_scatter_clr_f_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 3> phase_fnc_solar_clr_f(phase_fnc_solar_clr_f_p, 1, nd_profile, 1, nd_layer, 1, nd_direction);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "COPY_CLR_SOL";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = (n_cloud_top - 1);
  for (i = 1; i <= _e1; ++i) {
    if (l_rescale) {
      { const int _e2 = n_profile;
      for (l = 1; l <= _e2; ++l) {
        forward_scatter_clr_f(l, i) = forward_scatter_clr(l, i);
      } }
    }
    { const int _e3 = n_direction;
    for (k = 1; k <= _e3; ++k) {
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        phase_fnc_solar_clr_f(l, i, k) = phase_fnc_solar_clr(l, i, k);
      } }
    } }
  } }
  { const int _e5 = n_layer;
  for (i = n_cloud_top; i <= _e5; ++i) {
    if (l_rescale) {
      { const int _e6 = n_profile;
      for (l = 1; l <= _e6; ++l) {
        forward_scatter_clr_f(l, i) = forward_scatter(l, i);
      } }
    }
    { const int _e7 = n_direction;
    for (k = 1; k <= _e7; ++k) {
      { const int _e8 = n_profile;
      for (l = 1; l <= _e8; ++l) {
        phase_fnc_solar_clr_f(l, i, k) = phase_fnc_solar(l, i, k);
      } }
    } }
  } }
}

}  // namespace lfric::physics
