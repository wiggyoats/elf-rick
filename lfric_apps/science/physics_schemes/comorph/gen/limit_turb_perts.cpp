// limit_turb_perts (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/limit_turb_perts.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"

namespace lfric::physics::cm {

// limit_turb_perts (limit_turb_perts.f90 lines 35-191)
void limit_turb_perts(double* z_theta_p, double* z_rho_p, double* p_layer_centres_p, double* temperature_p, double* ftl_p, double* fqw_p, double* fu_rh_p, double* fv_rh_p, double* w_var_rh_p) {
  using atm_fields_bounds_mod::tdims;
  using atm_fields_bounds_mod::pdims;
  using nlsizes_namelist_mod::bl_levels;
  V3<double> z_theta{z_theta_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> z_rho{z_rho_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, pdims.k_start, (pdims.k_end) - (pdims.k_start) + 1};
  V3<double> p_layer_centres{p_layer_centres_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, tdims.k_start, (tdims.k_end) - (tdims.k_start) + 1};
  V3<double> temperature{temperature_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> ftl{ftl_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels)};
  V3<double> fqw{fqw_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels)};
  V3<double> fu_rh{fu_rh_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels)};
  V3<double> fv_rh{fv_rh_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels)};
  V3<double> w_var_rh{w_var_rh_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels)};
  const double max_tl = 2.0;
  const double max_uv = 5.0;
  const lg l_print_turb_perts_exceeded = false;
  [[maybe_unused]] A3<double> qsat(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, bl_levels);
  [[maybe_unused]] A2<double> qsat_rh(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end);
  [[maybe_unused]] A3<double> w_var_ratio(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end, 1, bl_levels);
  [[maybe_unused]] double interp = uninit_value<double>();
  [[maybe_unused]] double min_w = uninit_value<double>();
  [[maybe_unused]] double min_w_var = uninit_value<double>();
  [[maybe_unused]] int n_inc_w_var = uninit_value<int>();
  [[maybe_unused]] double mean_inc_w_var = uninit_value<double>();
  [[maybe_unused]] double max_inc_w_var = uninit_value<double>();
  [[maybe_unused]] int istat = uninit_value<int>();
  [[maybe_unused]] double max_qw = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  { const int _e1 = bl_levels;
  for (k = 1; k <= _e1; ++k) {
    qsat_wat_mix(&qsat(tdims.i_start, tdims.j_start, k), &temperature(tdims.i_start, tdims.j_start, k), &p_layer_centres(tdims.i_start, tdims.j_start, k), tdims.i_len);
  } }
  { const int _e2 = bl_levels;
  for (k = 1; k <= _e2; ++k) {
    if ((k == 1)) {
      { const int _e3 = pdims.j_end;
      for (j = pdims.j_start; j <= _e3; ++j) {
        { const int _e4 = pdims.i_end;
        for (i = pdims.i_start; i <= _e4; ++i) {
          qsat_rh(i, j) = qsat(i, j, k);
        } }
      } }
    } else {
      { const int _e5 = pdims.j_end;
      for (j = pdims.j_start; j <= _e5; ++j) {
        { const int _e6 = pdims.i_end;
        for (i = pdims.i_start; i <= _e6; ++i) {
          interp = (((z_rho(i, j, k) - z_theta(i, j, (k - 1)))) / ((z_theta(i, j, k) - z_theta(i, j, (k - 1)))));
          qsat_rh(i, j) = ((((1.0 - interp)) * qsat(i, j, (k - 1))) + (interp * qsat(i, j, k)));
        } }
      } }
    }
    { const int _e7 = pdims.j_end;
    for (j = pdims.j_start; j <= _e7; ++j) {
      { const int _e8 = pdims.i_end;
      for (i = pdims.i_start; i <= _e8; ++i) {
        max_qw = (0.5 * qsat_rh(i, j));
        min_w = std::max(std::max(std::abs(ftl(i, j, k)) / max_tl, std::abs(fqw(i, j, k)) / max_qw),
                         std::max(std::abs(fu_rh(i, j, k)) / max_uv, std::abs(fv_rh(i, j, k)) / max_uv));  // hand
        min_w_var = (min_w * min_w);
        w_var_ratio(i, j, k) = (min_w_var / w_var_rh(i, j, k));
        w_var_rh(i, j, k) = fmax2(w_var_rh(i, j, k), min_w_var);
      } }
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
