// imp_mix (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/imp_mix.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"

namespace lfric::physics::hoc {

// imp_mix (imp_mix.f90 lines 38-306)
void imp_mix(int bl_levels, V2<double> dtrdz_v, double* r_theta_levels_p, double* r_rho_levels_p, array_dims& r_dims, V2<double> gamma_rhokh_rdz_v, V1<double> gamma_rhok_dep_v, V2<double> f_field_v, V1<double> surf_dep_flux_v, V2<double> field_v) {
  using atm_fields_bounds_mod::pdims;
  V2<double> dtrdz = rebase(dtrdz_v, pdims.i_start, 1);
  V2<double> r_theta_levels{r_theta_levels_p, r_dims.i_start, (r_dims.i_end) - (r_dims.i_start) + 1, 0, (bl_levels) - (0) + 1};
  V2<double> r_rho_levels{r_rho_levels_p, r_dims.i_start, (r_dims.i_end) - (r_dims.i_start) + 1, 1, (bl_levels)};
  V2<double> gamma_rhokh_rdz = rebase(gamma_rhokh_rdz_v, pdims.i_start, 2);
  V1<double> gamma_rhok_dep = rebase(gamma_rhok_dep_v, pdims.i_start);
  V2<double> f_field = rebase(f_field_v, pdims.i_start, 1);
  V1<double> surf_dep_flux = rebase(surf_dep_flux_v, pdims.i_start);
  V2<double> field = rebase(field_v, pdims.i_start, 1);
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "IMP_MIX";
  [[maybe_unused]] A2<double> af(pdims.i_start, pdims.i_end, 1, bl_levels);
  [[maybe_unused]] A2<double> d_field(pdims.i_start, pdims.i_end, 1, bl_levels);
  [[maybe_unused]] double cf = uninit_value<double>();
  [[maybe_unused]] double rbf = uninit_value<double>();
  [[maybe_unused]] double r_sq = uninit_value<double>();
  [[maybe_unused]] double rr_sq = uninit_value<double>();
  [[maybe_unused]] int blm1 = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int km1 = uninit_value<int>();
  [[maybe_unused]] int kp1 = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] int pdims_omp_block = uninit_value<int>();
  [[maybe_unused]] int pdims_seg_block = uninit_value<int>();
  [[maybe_unused]] int max_threads = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  blm1 = (bl_levels - 1);
  max_threads = 1;
  pdims_omp_block = static_cast<int>(std::ceil((static_cast<double>(pdims.i_end) / max_threads)));
  pdims_seg_block = std::min<int>(pdims_omp_block, pdims.i_len);
  { const int _e1 = bl_levels;
  for (k = 2; k <= _e1; ++k) {
    { const int _e2 = pdims.i_end;
    for (i = pdims.i_start; i <= _e2; ++i) {
      r_sq = (r_rho_levels(i, k) * r_rho_levels(i, k));
      gamma_rhokh_rdz(i, k) = (r_sq * gamma_rhokh_rdz(i, k));
      f_field(i, k) = (r_sq * f_field(i, k));
    } }
  } }
  { const int _e3 = pdims.i_end;
  for (i = pdims.i_start; i <= _e3; ++i) {
    r_sq = (r_theta_levels(i, 0) * r_theta_levels(i, 0));
    gamma_rhok_dep(i) = (r_sq * gamma_rhok_dep(i));
    f_field(i, 1) = (r_sq * f_field(i, 1));
    surf_dep_flux(i) = (r_sq * surf_dep_flux(i));
    d_field(i, 1) = (-(dtrdz(i, 1) * (((f_field(i, 2) - f_field(i, 1)) - surf_dep_flux(i)))));
    cf = (-(dtrdz(i, 1) * gamma_rhok_dep(i)));
    af(i, 1) = (-(dtrdz(i, 1) * gamma_rhokh_rdz(i, 2)));
    rbf = (1.0 / (((1.0 - af(i, 1)) - cf)));
    d_field(i, 1) = (rbf * d_field(i, 1));
    af(i, 1) = (rbf * af(i, 1));
  } }
  { const int _e4 = pdims.i_end; const int _s5 = pdims_seg_block;
  for (ii = pdims.i_start; _s5 > 0 ? ii <= _e4 : ii >= _e4; ii += _s5) {
    { const int _e6 = blm1;
    for (k = 2; k <= _e6; ++k) {
      kp1 = (k + 1);
      km1 = (k - 1);
      { const int _e7 = std::min<int>(((ii + pdims_seg_block) - 1), pdims.i_end);
      for (i = ii; i <= _e7; ++i) {
        d_field(i, k) = (-(dtrdz(i, k) * ((f_field(i, kp1) - f_field(i, k)))));
        af(i, k) = (-(dtrdz(i, k) * gamma_rhokh_rdz(i, kp1)));
        cf = (-(dtrdz(i, k) * gamma_rhokh_rdz(i, k)));
        rbf = (1.0 / (((1.0 - af(i, k)) - (cf * ((1.0 + af(i, km1)))))));
        d_field(i, k) = (rbf * ((d_field(i, k) - (cf * d_field(i, km1)))));
        af(i, k) = (rbf * af(i, k));
      } }
    } }
  } }
  { const int _e8 = pdims.i_end;
  for (i = pdims.i_start; i <= _e8; ++i) {
    d_field(i, bl_levels) = (dtrdz(i, bl_levels) * f_field(i, bl_levels));
    cf = (-(dtrdz(i, bl_levels) * gamma_rhokh_rdz(i, bl_levels)));
    rbf = (1.0 / ((1.0 - (cf * ((1.0 + af(i, blm1)))))));
    d_field(i, bl_levels) = (rbf * ((d_field(i, bl_levels) - (cf * d_field(i, blm1)))));
    field(i, bl_levels) = (field(i, bl_levels) + d_field(i, bl_levels));
  } }
  { const int _e9 = pdims.i_end; const int _s10 = pdims_seg_block;
  for (ii = pdims.i_start; _s10 > 0 ? ii <= _e9 : ii >= _e9; ii += _s10) {
    { const int _e11 = 1; const int _s12 = (-1);
    for (k = blm1; _s12 > 0 ? k <= _e11 : k >= _e11; k += _s12) {
      { const int _e13 = std::min<int>(((ii + pdims_seg_block) - 1), pdims.i_end);
      for (i = ii; i <= _e13; ++i) {
        d_field(i, k) = (d_field(i, k) - (af(i, k) * d_field(i, (k + 1))));
        field(i, k) = (field(i, k) + d_field(i, k));
      } }
    } }
  } }
  { const int _e14 = bl_levels;
  for (k = 1; k <= _e14; ++k) {
    if ((k > 1)) {
      km1 = (k - 1);
      { const int _e15 = pdims.i_end;
      for (i = pdims.i_start; i <= _e15; ++i) {
        rr_sq = (1.0 / ((r_rho_levels(i, k) * r_rho_levels(i, k))));
        gamma_rhokh_rdz(i, k) = (rr_sq * gamma_rhokh_rdz(i, k));
        f_field(i, k) = (rr_sq * f_field(i, k));
        f_field(i, k) = (f_field(i, k) - (gamma_rhokh_rdz(i, k) * ((d_field(i, k) - d_field(i, km1)))));
      } }
    } else {
      { const int _e16 = pdims.i_end;
      for (i = pdims.i_start; i <= _e16; ++i) {
        rr_sq = (1.0 / ((r_theta_levels(i, 0) * r_theta_levels(i, 0))));
        gamma_rhok_dep(i) = (rr_sq * gamma_rhok_dep(i));
        f_field(i, 1) = (rr_sq * f_field(i, 1));
        surf_dep_flux(i) = (rr_sq * surf_dep_flux(i));
        surf_dep_flux(i) = (surf_dep_flux(i) - (gamma_rhok_dep(i) * d_field(i, 1)));
      } }
    }
  } }
  return;
}

}  // namespace lfric::physics::hoc
