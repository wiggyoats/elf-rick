// mym_diff_matcoef (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/mym_diff_matcoef.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_option_mod.hpp"

namespace lfric::physics::hoc {

// mym_diff_matcoef (mym_diff_matcoef.f90 lines 36-220)
void mym_diff_matcoef(int bl_levels, double coef, double* z_uv_p, double* z_tq_p, double* dfm_p, double* aa_p, double* bb_p, double* cc_p) {
  using atm_fields_bounds_mod::pdims;
  using atm_fields_bounds_mod::tdims_s;
  using atm_fields_bounds_mod::tdims;
  using mym_option_mod::l_my_extra_level;
  using mym_option_mod::tke_levels;
  V3<double> z_uv{z_uv_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, ((bl_levels + 1))};
  V3<double> z_tq{z_tq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> dfm{dfm_p, tdims_s.i_start, (tdims_s.i_end) - (tdims_s.i_start) + 1, tdims_s.j_start, (tdims_s.j_end) - (tdims_s.j_start) + 1, 1, (bl_levels)};
  V3<double> aa{aa_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (tke_levels)};
  V3<double> bb{bb_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (tke_levels)};
  V3<double> cc{cc_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (tke_levels)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "MYM_DIFF_MATCOEF";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int k_start = uninit_value<int>();
  [[maybe_unused]] double km_m1 = uninit_value<double>();
  [[maybe_unused]] double km_p1 = uninit_value<double>();
  [[maybe_unused]] A3<double> r_dr_rho(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> r_dr_theta(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> weight1(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> weight2(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  k = 1;
  { const int _e1 = tdims.j_end;
  for (j = tdims.j_start; j <= _e1; ++j) {
    { const int _e2 = tdims.i_end;
    for (i = tdims.i_start; i <= _e2; ++i) {
      r_dr_theta(i, j, k) = (1.0 / ((z_uv(i, j, (k + 1)) - z_uv(i, j, k))));
      r_dr_rho(i, j, k) = (1.0 / z_tq(i, j, k));
      weight1(i, j, k) = (z_uv(i, j, k) * r_dr_rho(i, j, k));
      weight2(i, j, k) = (((z_tq(i, j, k) - z_uv(i, j, k))) * r_dr_rho(i, j, k));
    } }
  } }
  { const int _e3 = tke_levels;
  for (k = 2; k <= _e3; ++k) {
    { const int _e4 = tdims.j_end;
    for (j = tdims.j_start; j <= _e4; ++j) {
      { const int _e5 = tdims.i_end;
      for (i = tdims.i_start; i <= _e5; ++i) {
        r_dr_theta(i, j, k) = (1.0 / ((z_uv(i, j, (k + 1)) - z_uv(i, j, k))));
        r_dr_rho(i, j, k) = (1.0 / ((z_tq(i, j, k) - z_tq(i, j, (k - 1)))));
        weight1(i, j, k) = (((z_uv(i, j, k) - z_tq(i, j, (k - 1)))) * r_dr_rho(i, j, k));
        weight2(i, j, k) = (((z_tq(i, j, k) - z_uv(i, j, k))) * r_dr_rho(i, j, k));
      } }
    } }
  } }
  k = 2;
  { const int _e6 = tdims.j_end;
  for (j = tdims.j_start; j <= _e6; ++j) {
    { const int _e7 = tdims.i_end;
    for (i = tdims.i_start; i <= _e7; ++i) {
      km_m1 = (coef * dfm(i, j, k));
      km_p1 = (coef * (((weight1(i, j, k) * dfm(i, j, (k + 1))) + (weight2(i, j, k) * dfm(i, j, k)))));
      cc(i, j, k) = ((km_p1 * r_dr_rho(i, j, k)) * r_dr_theta(i, j, (k - 1)));
      aa(i, j, k) = ((km_m1 * r_dr_rho(i, j, (k - 1))) * r_dr_theta(i, j, (k - 1)));
      bb(i, j, k) = ((-aa(i, j, k)) - cc(i, j, k));
    } }
  } }
  { const int _e8 = (tke_levels - 1);
  for (k = 3; k <= _e8; ++k) {
    { const int _e9 = tdims.j_end;
    for (j = tdims.j_start; j <= _e9; ++j) {
      { const int _e10 = tdims.i_end;
      for (i = tdims.i_start; i <= _e10; ++i) {
        km_m1 = (coef * (((weight1(i, j, (k - 1)) * dfm(i, j, k)) + (weight2(i, j, (k - 1)) * dfm(i, j, (k - 1))))));
        km_p1 = (coef * (((weight1(i, j, k) * dfm(i, j, (k + 1))) + (weight2(i, j, k) * dfm(i, j, k)))));
        cc(i, j, k) = ((km_p1 * r_dr_rho(i, j, k)) * r_dr_theta(i, j, (k - 1)));
        aa(i, j, k) = ((km_m1 * r_dr_rho(i, j, (k - 1))) * r_dr_theta(i, j, (k - 1)));
        bb(i, j, k) = ((-aa(i, j, k)) - cc(i, j, k));
      } }
    } }
  } }
  k = tke_levels;
  { const int _e11 = tdims.j_end;
  for (j = tdims.j_start; j <= _e11; ++j) {
    { const int _e12 = tdims.i_end;
    for (i = tdims.i_start; i <= _e12; ++i) {
      km_m1 = (coef * (((weight1(i, j, (k - 1)) * dfm(i, j, k)) + (weight2(i, j, (k - 1)) * dfm(i, j, (k - 1))))));
      km_p1 = ((coef * weight2(i, j, k)) * dfm(i, j, k));
      cc(i, j, k) = ((km_p1 * r_dr_rho(i, j, k)) * r_dr_theta(i, j, (k - 1)));
      aa(i, j, k) = ((km_m1 * r_dr_rho(i, j, (k - 1))) * r_dr_theta(i, j, (k - 1)));
      bb(i, j, k) = ((-aa(i, j, k)) - cc(i, j, k));
    } }
  } }
  if (l_my_extra_level) {
    throw std::runtime_error("mym_diff_matcoef: lines 189-199 not ported (not run in the BOMEX reference)");
  } else {
    k_start = 2;
    { const int _e13 = tdims.j_end;
    for (j = tdims.j_start; j <= _e13; ++j) {
      { const int _e14 = tdims.i_end;
      for (i = tdims.i_start; i <= _e14; ++i) {
        aa(i, j, 1) = 0.0;
        bb(i, j, 1) = 0.0;
        cc(i, j, 1) = 0.0;
      } }
    } }
  }
  { const int _e15 = tdims.j_end;
  for (j = tdims.j_start; j <= _e15; ++j) {
    { const int _e16 = tdims.i_end;
    for (i = tdims.i_start; i <= _e16; ++i) {
      aa(i, j, k_start) = 0.0;
      cc(i, j, tke_levels) = 0.0;
    } }
  } }
  return;
}

}  // namespace lfric::physics::hoc
