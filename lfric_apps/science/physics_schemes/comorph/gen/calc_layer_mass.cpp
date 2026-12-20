// calc_layer_mass (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_layer_mass.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// calc_layer_mass (calc_layer_mass.f90 lines 30-198)
void calc_layer_mass(int* lb_rho_p, int* ub_rho_p, double* rho_dry_p, int* lb_rs_p, int* ub_rs_p, double* r_surf_p, int* lb_h_p, int* ub_h_p, double* height_half_p, double* layer_mass_p) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::l_spherical_coord;
  V1<int> lb_rho{lb_rho_p, 1};
  V1<int> ub_rho{ub_rho_p, 1};
  V3<double> rho_dry{rho_dry_p, lb_rho(1), (ub_rho(1)) - (lb_rho(1)) + 1, lb_rho(2), (ub_rho(2)) - (lb_rho(2)) + 1, lb_rho(3), (ub_rho(3)) - (lb_rho(3)) + 1};
  V1<int> lb_rs{lb_rs_p, 1};
  V1<int> ub_rs{ub_rs_p, 1};
  V2<double> r_surf{r_surf_p, lb_rs(1), (ub_rs(1)) - (lb_rs(1)) + 1, lb_rs(2), (ub_rs(2)) - (lb_rs(2)) + 1};
  V1<int> lb_h{lb_h_p, 1};
  V1<int> ub_h{ub_h_p, 1};
  V3<double> height_half{height_half_p, lb_h(1), (ub_h(1)) - (lb_h(1)) + 1, lb_h(2), (ub_h(2)) - (lb_h(2)) + 1, lb_h(3), (ub_h(3)) - (lb_h(3)) + 1};
  V3<double> layer_mass{layer_mass_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  const double one = 1.0;
  const double third = (1.0 / 3.0);
  [[maybe_unused]] A2<double> z1_plus_z2(1, nx_full, 1, ny_full);
  [[maybe_unused]] A2<double> rrs_sq(1, nx_full, 1, ny_full);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  { const int _e1 = k_top_conv;
  for (k = k_bot_conv; k <= _e1; ++k) {
    { const int _e2 = ny_full;
    for (j = 1; j <= _e2; ++j) {
      { const int _e3 = nx_full;
      for (i = 1; i <= _e3; ++i) {
        layer_mass(i, j, k) = (height_half(i, j, (k + 1)) - height_half(i, j, k));
      } }
    } }
  } }
  if (l_spherical_coord) {
    { const int _e4 = ny_full;
    for (j = 1; j <= _e4; ++j) {
      { const int _e5 = nx_full;
      for (i = 1; i <= _e5; ++i) {
        rrs_sq(i, j) = (one / ((r_surf(i, j) * r_surf(i, j))));
      } }
    } }
    { const int _e6 = k_top_conv;
    for (k = k_bot_conv; k <= _e6; ++k) {
      { const int _e7 = ny_full;
      for (j = 1; j <= _e7; ++j) {
        { const int _e8 = nx_full;
        for (i = 1; i <= _e8; ++i) {
          z1_plus_z2(i, j) = (height_half(i, j, k) + height_half(i, j, (k + 1)));
        } }
      } }
      { const int _e9 = ny_full;
      for (j = 1; j <= _e9; ++j) {
        { const int _e10 = nx_full;
        for (i = 1; i <= _e10; ++i) {
          layer_mass(i, j, k) = (layer_mass(i, j, k) * (((one + (z1_plus_z2(i, j) / r_surf(i, j))) + ((third * ((((z1_plus_z2(i, j) * z1_plus_z2(i, j))) - ((height_half(i, j, k) * height_half(i, j, (k + 1))))))) * rrs_sq(i, j)))));
        } }
      } }
    } }
  }
  { const int _e11 = k_top_conv;
  for (k = k_bot_conv; k <= _e11; ++k) {
    { const int _e12 = ny_full;
    for (j = 1; j <= _e12; ++j) {
      { const int _e13 = nx_full;
      for (i = 1; i <= _e13; ++i) {
        layer_mass(i, j, k) = (layer_mass(i, j, k) * rho_dry(i, j, k));
      } }
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
