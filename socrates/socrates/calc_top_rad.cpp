// calc_top_rad (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/calc_top_rad.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"

namespace lfric::physics {

// calc_top_rad (calc_top_rad.f90 lines 35-167)
void calc_top_rad(int n_profile, double* tau_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int n_direction, double* mu_v_p, double* flux_inc_down_p, double* radiance_p, int nd_profile, int nd_layer, int nd_direction, int nd_viewing_level) {
  using rad_ccf::pi;
  Fa<double, 2> tau(tau_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 1> i_rad_layer(i_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 1> frac_rad_layer(frac_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 2> mu_v(mu_v_p, 1, nd_profile, 1, nd_direction);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 3> radiance(radiance_p, 1, nd_profile, 1, nd_viewing_level, 1, nd_direction);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "CALC_TOP_RAD";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int iv = uninit_value<int>();
  [[maybe_unused]] int id = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int n_list_down = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> list_down; list_down.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 2> tau_c; tau_c.allocate(1, nd_profile, 1, nd_viewing_level);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_viewing_level;
  for (iv = 1; iv <= _e1; ++iv) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      tau_c(l, iv) = (frac_rad_layer(iv) * tau(l, i_rad_layer(iv)));
    } }
    { const int _e3 = 1; const int _s4 = (-1);
    for (i = (i_rad_layer(iv) - 1); _s4 > 0 ? i <= _e3 : i >= _e3; i += _s4) {
      { const int _e5 = n_profile;
      for (l = 1; l <= _e5; ++l) {
        tau_c(l, iv) = (tau_c(l, iv) + tau(l, i));
      } }
    } }
  } }
  { const int _e6 = n_direction;
  for (id = 1; id <= _e6; ++id) {
    n_list_down = 0;
    { const int _e7 = n_profile;
    for (l = 1; l <= _e7; ++l) {
      if ((mu_v(l, id) < 0.0e+00)) {
        n_list_down = (n_list_down + 1);
        list_down(n_list_down) = l;
      }
    } }
    { const int _e8 = n_viewing_level;
    for (iv = 1; iv <= _e8; ++iv) {
      { const int _e9 = n_list_down;
      for (ll = 1; ll <= _e9; ++ll) {
        l = list_down(ll);
        radiance(l, iv, id) = (radiance(l, iv, id) + (((flux_inc_down(l) / pi)) * std::exp((tau_c(l, iv) / mu_v(l, id)))));
      } }
    } }
  } }
}

}  // namespace lfric::physics
