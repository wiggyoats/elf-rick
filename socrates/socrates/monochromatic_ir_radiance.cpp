// monochromatic_ir_radiance (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/monochromatic_ir_radiance.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// monochromatic_ir_radiance (monochromatic_ir_radiance.f90 lines 31-155)
void monochromatic_ir_radiance(int n_profile, int n_layer, double* tau_p, double* rad_inc_down_p, double* diff_planck_p, double* source_ground_p, double* albedo_surface_diff_p, double secant_ray, double* radiance_p, int nd_profile, int nd_layer) {
  Fa<double, 2> tau(tau_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> rad_inc_down(rad_inc_down_p, 1, nd_profile);
  Fa<double, 2> diff_planck(diff_planck_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> source_ground(source_ground_p, 1, nd_profile);
  Fa<double, 1> albedo_surface_diff(albedo_surface_diff_p, 1, nd_profile);
  Fa<double, 2> radiance(radiance_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "MONOCHROMATIC_IR_RADIANCE";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> trans; trans.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> source_up; source_up.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> source_down; source_down.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] double eps_r = uninit_value<double>();
  [[maybe_unused]] double sq_eps_r = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  eps_r = std::numeric_limits<double>::epsilon();
  sq_eps_r = std::sqrt(eps_r);
  { const int _e1 = n_layer;
  for (i = 1; i <= _e1; ++i) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      trans(l, i) = std::exp((-(secant_ray * tau(l, i))));
    } }
  } }
  { const int _e3 = n_layer;
  for (i = 1; i <= _e3; ++i) {
    { const int _e4 = n_profile;
    for (l = 1; l <= _e4; ++l) {
      source_up(l, i) = (((((1.0e+00 - trans(l, i)) + sq_eps_r)) * diff_planck(l, i)) / (((secant_ray * tau(l, i)) + sq_eps_r)));
      source_down(l, i) = (-source_up(l, i));
    } }
  } }
  { const int _e5 = n_profile;
  for (l = 1; l <= _e5; ++l) {
    radiance(l, 2) = rad_inc_down(l);
  } }
  { const int _e6 = n_layer;
  for (i = 1; i <= _e6; ++i) {
    { const int _e7 = n_profile;
    for (l = 1; l <= _e7; ++l) {
      radiance(l, ((2 * i) + 2)) = ((trans(l, i) * radiance(l, (2 * i))) + source_down(l, i));
    } }
  } }
  { const int _e8 = n_profile;
  for (l = 1; l <= _e8; ++l) {
    radiance(l, ((2 * n_layer) + 1)) = (source_ground(l) + (albedo_surface_diff(l) * radiance(l, ((2 * n_layer) + 2))));
  } }
  { const int _e9 = 1; const int _s10 = (-1);
  for (i = n_layer; _s10 > 0 ? i <= _e9 : i >= _e9; i += _s10) {
    { const int _e11 = n_profile;
    for (l = 1; l <= _e11; ++l) {
      radiance(l, ((2 * i) - 1)) = ((trans(l, i) * radiance(l, ((2 * i) + 1))) + source_up(l, i));
    } }
  } }
}

}  // namespace lfric::physics
