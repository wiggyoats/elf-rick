// solver_no_scat (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/solver_no_scat.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// solver_no_scat (solver_no_scat.f90 lines 25-109)
void solver_no_scat(int n_profile, int n_layer, double* trans_p, double* s_down_p, double* s_up_p, double* diffuse_albedo_p, double* flux_inc_down_p, double* d_planck_flux_surface_p, double* flux_total_p, int nd_profile, int nd_layer) {
  Fa<double, 2> trans(trans_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_down(s_down_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_up(s_up_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> diffuse_albedo(diffuse_albedo_p, 1, nd_profile);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 1> d_planck_flux_surface(d_planck_flux_surface_p, 1, nd_profile);
  Fa<double, 2> flux_total(flux_total_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SOLVER_NO_SCAT";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_profile;
  for (l = 1; l <= _e1; ++l) {
    flux_total(l, 2) = flux_inc_down(l);
  } }
  { const int _e2 = n_layer;
  for (i = 1; i <= _e2; ++i) {
    { const int _e3 = n_profile;
    for (l = 1; l <= _e3; ++l) {
      flux_total(l, ((2 * i) + 2)) = (s_down(l, i) + (trans(l, i) * flux_total(l, (2 * i))));
    } }
  } }
  { const int _e4 = n_profile;
  for (l = 1; l <= _e4; ++l) {
    flux_total(l, ((2 * n_layer) + 1)) = ((((1.0 - diffuse_albedo(l))) * d_planck_flux_surface(l)) + (diffuse_albedo(l) * flux_total(l, ((2 * n_layer) + 2))));
  } }
  { const int _e5 = 1; const int _s6 = (-1);
  for (i = n_layer; _s6 > 0 ? i <= _e5 : i >= _e5; i += _s6) {
    { const int _e7 = n_profile;
    for (l = 1; l <= _e7; ++l) {
      flux_total(l, ((2 * i) - 1)) = (s_up(l, i) + (trans(l, i) * flux_total(l, ((2 * i) + 1))));
    } }
  } }
}

}  // namespace lfric::physics
