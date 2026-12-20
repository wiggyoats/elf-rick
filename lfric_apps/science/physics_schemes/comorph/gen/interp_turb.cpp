// interp_turb (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/interp_turb.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"

namespace lfric::physics::cm {

// interp_turb (interp_turb.f90 lines 32-160)
void interp_turb(double* z_rho_p, double* z_theta_p, double* bl_w_var_p, double* fb_surf_p, double* zh_p, double* u_s_p, double* taux_p_p, double* tauy_p_p, double* w_var_rh_p, double* fu_rh_p, double* fv_rh_p) {
  using nlsizes_namelist_mod::row_length;
  using nlsizes_namelist_mod::rows;
  using nlsizes_namelist_mod::model_levels;
  using nlsizes_namelist_mod::bl_levels;
  using atm_fields_bounds_mod::tdims;
  using atm_fields_bounds_mod::pdims;
  V3<double> z_rho{z_rho_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> z_theta{z_theta_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> bl_w_var{bl_w_var_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V2<double> fb_surf{fb_surf_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> zh{zh_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> u_s{u_s_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V3<double> taux_p{taux_p_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 0, ((bl_levels - 1)) - (0) + 1};
  V3<double> tauy_p{tauy_p_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 0, ((bl_levels - 1)) - (0) + 1};
  V3<double> w_var_rh{w_var_rh_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels) - (1) + 1};
  V3<double> fu_rh{fu_rh_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels) - (1) + 1};
  V3<double> fv_rh{fv_rh_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels) - (1) + 1};
  const double two_thirds = (2.0 / 3.0);
  [[maybe_unused]] double interp = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  { const int _e1 = pdims.j_end;
  for (j = pdims.j_start; j <= _e1; ++j) {
    { const int _e2 = pdims.i_end;
    for (i = pdims.i_start; i <= _e2; ++i) {
      if ((fb_surf(i, j) > 0.0)) {
        w_var_rh(i, j, 1) = frpow(((((0.25 * zh(i, j)) * fb_surf(i, j)) + ((u_s(i, j) * u_s(i, j)) * u_s(i, j)))), two_thirds);
      } else {
        w_var_rh(i, j, 1) = (u_s(i, j) * u_s(i, j));
      }
      fu_rh(i, j, 1) = taux_p(i, j, 0);
      fv_rh(i, j, 1) = tauy_p(i, j, 0);
    } }
  } }
  { const int _e3 = (bl_levels - 1);
  for (k = 2; k <= _e3; ++k) {
    { const int _e4 = pdims.j_end;
    for (j = pdims.j_start; j <= _e4; ++j) {
      { const int _e5 = pdims.i_end;
      for (i = pdims.i_start; i <= _e5; ++i) {
        interp = (((z_rho(i, j, k) - z_theta(i, j, (k - 1)))) / ((z_theta(i, j, k) - z_theta(i, j, (k - 1)))));
        w_var_rh(i, j, k) = ((((1.0 - interp)) * bl_w_var(i, j, (k - 1))) + (interp * bl_w_var(i, j, k)));
        fu_rh(i, j, k) = ((((1.0 - interp)) * taux_p(i, j, (k - 1))) + (interp * taux_p(i, j, k)));
        fv_rh(i, j, k) = ((((1.0 - interp)) * tauy_p(i, j, (k - 1))) + (interp * tauy_p(i, j, k)));
      } }
    } }
  } }
  k = bl_levels;
  { const int _e6 = pdims.j_end;
  for (j = pdims.j_start; j <= _e6; ++j) {
    { const int _e7 = pdims.i_end;
    for (i = pdims.i_start; i <= _e7; ++i) {
      interp = (((z_rho(i, j, k) - z_theta(i, j, (k - 1)))) / ((z_theta(i, j, k) - z_theta(i, j, (k - 1)))));
      w_var_rh(i, j, k) = (((1.0 - interp)) * bl_w_var(i, j, (k - 1)));
      fu_rh(i, j, k) = (((1.0 - interp)) * taux_p(i, j, (k - 1)));
      fv_rh(i, j, k) = (((1.0 - interp)) * tauy_p(i, j, (k - 1)));
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
