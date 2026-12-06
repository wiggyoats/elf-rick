// rescale_phase_fnc (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/rescale_phase_fnc.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// rescale_phase_fnc (rescale_phase_fnc.f90 lines 28-184)
void rescale_phase_fnc(int n_profile, int i_layer_first, int i_layer_last, int n_direction, double* cos_sol_view_p, int n_order_phase, double* phase_fnc_p, double* forward_scatter_p, double* forward_solar_p, lg l_rescale_solar_phf, int n_order_phase_solar, double* phase_fnc_solar_p, int nd_profile, int nd_radiance_profile, int nd_layer, int id_1, int nd_direction, int nd_max_order) {
  Fa<double, 2> cos_sol_view(cos_sol_view_p, 1, nd_radiance_profile, 1, nd_direction);
  Fa<double, 3> phase_fnc(phase_fnc_p, 1, nd_profile, id_1, nd_layer, 1, nd_max_order);
  Fa<double, 2> forward_scatter(forward_scatter_p, 1, nd_profile, id_1, nd_layer);
  Fa<double, 2> forward_solar(forward_solar_p, 1, nd_profile, id_1, nd_layer);
  Fa<double, 3> phase_fnc_solar(phase_fnc_solar_p, 1, nd_radiance_profile, id_1, nd_layer, 1, nd_direction);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "RESCALE_PHASE_FNC";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int id = uninit_value<int>();
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] double cnst1 = uninit_value<double>();
  [[maybe_unused]] Fal<double, 1> p_legendre_ls; p_legendre_ls.allocate(1, nd_radiance_profile);
  [[maybe_unused]] Fal<double, 1> p_legendre_ls_m1; p_legendre_ls_m1.allocate(1, nd_radiance_profile);
  [[maybe_unused]] Fal<double, 1> p_legendre_tmp; p_legendre_tmp.allocate(1, nd_radiance_profile);
  [[maybe_unused]] Fal<double, 1> peak; peak.allocate(1, nd_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_order_phase;
  for (k = 1; k <= _e1; ++k) {
    { const int _e2 = i_layer_last;
    for (i = i_layer_first; i <= _e2; ++i) {
      { const int _e3 = n_profile;
      for (l = 1; l <= _e3; ++l) {
        phase_fnc(l, i, k) = (((phase_fnc(l, i, k) - forward_scatter(l, i))) / ((1.0e+00 - forward_scatter(l, i))));
      } }
    } }
  } }
  if (l_rescale_solar_phf) {
    { const int _e4 = n_direction;
    for (id = 1; id <= _e4; ++id) {
      { const int _e5 = n_profile;
      for (l = 1; l <= _e5; ++l) {
        p_legendre_ls_m1(l) = 1.0e+00;
        p_legendre_ls(l) = cos_sol_view(l, id);
        peak(l) = (1.0e+00 + (p_legendre_ls(l) * static_cast<double>(((2 * 1) + 1))));
      } }
      { const int _e6 = n_order_phase_solar;
      for (ls = 2; ls <= _e6; ++ls) {
        cnst1 = (1.0e+00 - (1.0e+00 / static_cast<double>(ls)));
        { const int _e7 = n_profile;
        for (l = 1; l <= _e7; ++l) {
          p_legendre_tmp(l) = p_legendre_ls(l);
          p_legendre_ls(l) = (((((1.0e+00 + cnst1)) * p_legendre_ls(l)) * cos_sol_view(l, id)) - (cnst1 * p_legendre_ls_m1(l)));
          p_legendre_ls_m1(l) = p_legendre_tmp(l);
          peak(l) = (peak(l) + (static_cast<double>(((2 * ls) + 1)) * p_legendre_ls(l)));
        } }
      } }
      { const int _e8 = i_layer_last;
      for (i = i_layer_first; i <= _e8; ++i) {
        { const int _e9 = n_profile;
        for (l = 1; l <= _e9; ++l) {
          phase_fnc_solar(l, i, id) = (((phase_fnc_solar(l, i, id) - (forward_solar(l, i) * peak(l)))) / ((1.0e+00 - forward_scatter(l, i))));
        } }
      } }
    } }
  }
}

}  // namespace lfric::physics
