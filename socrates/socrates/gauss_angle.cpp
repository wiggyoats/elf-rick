// gauss_angle (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/gauss_angle.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"
#include "physics/socrates/modules/gaussian_weight_pcf.hpp"
#include "physics/socrates/monochromatic_ir_radiance.hpp"

namespace lfric::physics {

// gauss_angle (gauss_angle.f90 lines 35-164)
void gauss_angle(int n_profile, int n_layer, int n_order_gauss, double* tau_p, double* flux_inc_down_p, double* diff_planck_p, double* source_ground_p, double* albedo_surface_diff_p, double* flux_diffuse_p, int nd_profile, int nd_layer) {
  using rad_ccf::pi;
  auto gauss_weight = [](int, int) -> double { throw std::runtime_error("gauss_angle: gaussian_weight_pcf not ported"); };
  auto gauss_point = [](int, int) -> double { throw std::runtime_error("gauss_angle: gaussian_weight_pcf not ported"); };
  Fa<double, 2> tau(tau_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 2> diff_planck(diff_planck_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> source_ground(source_ground_p, 1, nd_profile);
  Fa<double, 1> albedo_surface_diff(albedo_surface_diff_p, 1, nd_profile);
  Fa<double, 2> flux_diffuse(flux_diffuse_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "GAUSS_ANGLE";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> flux_stream; flux_stream.allocate(1, nd_profile, 1, ((2 * nd_layer) + 2));
  [[maybe_unused]] double secant_ray = uninit_value<double>();
  [[maybe_unused]] Fal<double, 2> diff_planck_rad; diff_planck_rad.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 1> source_ground_rad; source_ground_rad.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> radiance_inc; radiance_inc.allocate(1, nd_profile);
  [[maybe_unused]] double weight_stream = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_profile;
  for (l = 1; l <= _e1; ++l) {
    source_ground_rad(l) = (source_ground(l) / pi);
    radiance_inc(l) = (flux_inc_down(l) / pi);
  } }
  { const int _e2 = n_layer;
  for (i = 1; i <= _e2; ++i) {
    { const int _e3 = n_profile;
    for (l = 1; l <= _e3; ++l) {
      diff_planck_rad(l, i) = (diff_planck(l, i) / pi);
    } }
  } }
  { const int _e4 = ((2 * n_layer) + 2);
  for (i = 1; i <= _e4; ++i) {
    { const int _e5 = n_profile;
    for (l = 1; l <= _e5; ++l) {
      flux_diffuse(l, i) = 0.0;
    } }
  } }
  { const int _e6 = n_order_gauss;
  for (k = 1; k <= _e6; ++k) {
    secant_ray = (2.0e+00 / ((gauss_point(k, n_order_gauss) + 1.0e+00)));
    monochromatic_ir_radiance(n_profile, n_layer, tau.p, radiance_inc.p, diff_planck_rad.p, source_ground_rad.p, albedo_surface_diff.p, secant_ray, flux_stream.p, nd_profile, nd_layer);
    weight_stream = (((5.0e-01 * pi) * gauss_weight(k, n_order_gauss)) * ((gauss_point(k, n_order_gauss) + 1.0e+00)));
    { const int _e7 = ((2 * n_layer) + 2);
    for (i = 1; i <= _e7; ++i) {
      { const int _e8 = n_profile;
      for (l = 1; l <= _e8; ++l) {
        flux_diffuse(l, i) = (flux_diffuse(l, i) + (weight_stream * flux_stream(l, i)));
      } }
    } }
  } }
}

}  // namespace lfric::physics
