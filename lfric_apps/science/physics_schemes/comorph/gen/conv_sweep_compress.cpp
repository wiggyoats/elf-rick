// conv_sweep_compress (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/conv_sweep_compress.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/grid_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/env_half_mod.hpp"
#include "science/physics_schemes/comorph/gen/set_l_within_bl.hpp"
#include "science/physics_schemes/comorph/gen/grid_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/compress.hpp"
#include "science/physics_schemes/comorph/gen/force_cloudfrac_consistency.hpp"
#include "science/physics_schemes/comorph/gen/env_half_mod.hpp"

namespace lfric::physics::cm {

// conv_sweep_compress (conv_sweep_compress.f90 lines 30-270)
void conv_sweep_compress(int k, int k_next, int dk, int max_points, int ij_first, int ij_last, int n_fields_tot, lg l_to_full_level, cmpr_type& cmpr, grid_type& grid, turb_type& turb, fields_type& fields, double* virt_temp_p, double* virt_temp_half_p, double* layer_mass_p, float* sum_massflux_p, float* delta_tv_p, lg* l_within_bl_p, float* grid_k_super_p, float* grid_half_super_p, float* env_k_fields_p, float* env_k_super_p, float* env_half_super_p, float* layer_mass_step_p, float* frac_level_step_p, float* delta_tv_cmpr_p, float* sum_massflux_cmpr_p, int* index_ij_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::l_cv_cloudfrac;
  using grid_type_mod::i_height;
  using grid_type_mod::n_grid;
  using fields_type_mod::field_positive;
  using fields_type_mod::i_cf_liq;
  using fields_type_mod::i_wind_w;
  using env_half_mod::n_env_half;
  using env_half_mod::i_virt_temp;
  using env_half_mod::i_wind_w_half;
  V3<double> virt_temp{virt_temp_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<double> virt_temp_half{virt_temp_half_p, 1, (nx_full), 1, (ny_full), k_bot_conv, ((k_top_conv + 1)) - (k_bot_conv) + 1};
  V3<double> layer_mass{layer_mass_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V1<float> sum_massflux{sum_massflux_p, ij_first};
  V1<float> delta_tv{delta_tv_p, ij_first};
  V1<lg> l_within_bl{l_within_bl_p, 1};
  V2<float> grid_k_super{grid_k_super_p, 1, (max_points), 1, (n_grid)};
  V2<float> grid_half_super{grid_half_super_p, 1, (max_points), 1, (n_grid)};
  V2<float> env_k_fields{env_k_fields_p, 1, (max_points), 1, (n_fields_tot)};
  V2<float> env_k_super{env_k_super_p, 1, (max_points), 1, (n_env_half)};
  V2<float> env_half_super{env_half_super_p, 1, (max_points), 1, (n_env_half)};
  V1<float> layer_mass_step{layer_mass_step_p, 1};
  V1<float> frac_level_step{frac_level_step_p, 1};
  V1<float> delta_tv_cmpr{delta_tv_cmpr_p, 1};
  V1<float> sum_massflux_cmpr{sum_massflux_cmpr_p, 1};
  V1<int> index_ij{index_ij_p, 1};
  [[maybe_unused]] A1<float> layer_mass_work(1, cmpr.n_points);
  [[maybe_unused]] A1<float> height_work(1, cmpr.n_points);
  [[maybe_unused]] A1<int> lb(1, 3);
  [[maybe_unused]] A1<int> ub(1, 3);
  [[maybe_unused]] A1<int> lb2(1, 2);
  [[maybe_unused]] A1<int> ub2(1, 2);
  [[maybe_unused]] int k_half = uninit_value<int>();
  [[maybe_unused]] int k_full = uninit_value<int>();
  [[maybe_unused]] int k_half_other = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  if (l_to_full_level) {
    k_half = (k_next - dk);
    k_full = (k - dk);
    k_half_other = k_next;
  } else {
    k_half = k_next;
    k_full = (k + dk);
    k_half_other = (k_next - dk);
  }
  for (int _i1 = 1; _i1 <= 3; ++_i1)
    lb(_i1) = grid.height_half.lb(_i1 - (1) + 1);
  for (int _i2 = 1; _i2 <= 3; ++_i2)
    ub(_i2) = grid.height_half.ub(_i2 - (1) + 1);
  for (int _i3 = 1; _i3 <= 2; ++_i3)
    lb2(_i3) = turb.z_bl_top.lb(_i3 - (1) + 1);
  for (int _i4 = 1; _i4 <= 2; ++_i4)
    ub2(_i4) = turb.z_bl_top.ub(_i4 - (1) + 1);
  set_l_within_bl(cmpr, k, ptr(lb), ptr(ub), ptr(grid.height_half), ptr(lb2), ptr(ub2), ptr(turb.z_bl_top), ptr(l_within_bl));
  grid_compress(grid, cmpr, &k, cm_tmp(grid_k_super.view()), &k_half, cm_tmp(grid_half_super.view()));
  { const int _e5 = n_fields_tot;
  for (i_field = 1; i_field <= _e5; ++i_field) {
    for (int _i6 = 1; _i6 <= 3; ++_i6)
      lb(_i6) = fields.list(i_field).pt.lb(_i6 - (1) + 1);
    for (int _i7 = 1; _i7 <= 3; ++_i7)
      ub(_i7) = fields.list(i_field).pt.ub(_i7 - (1) + 1);
    compress(cmpr, &lb(1), &ub(1), &fields.list(i_field).pt(fields.list(i_field).pt.lb(1), fields.list(i_field).pt.lb(2), k), &env_k_fields(1, i_field));
    if (field_positive(i_field)) {
      { const int _e8 = cmpr.n_points;
      for (ic = 1; ic <= _e8; ++ic) {
        env_k_fields(ic, i_field) = fmax2(env_k_fields(ic, i_field), zero);
      } }
    }
  } }
  if (l_cv_cloudfrac) {
    force_cloudfrac_consistency(cmpr.n_points, max_points, &env_k_fields(1, i_cf_liq));
  }
  lb(1 + 0) = 1;
  lb(1 + 1) = 1;
  lb(1 + 2) = k_bot_conv;
  ub(1 + 0) = nx_full;
  ub(1 + 1) = ny_full;
  ub(1 + 2) = k_top_conv;
  compress(cmpr, &lb(1), &ub(1), &virt_temp(1, 1, k), &env_k_super(1, i_virt_temp));
  { const int _e11 = cmpr.n_points;
  for (ic = 1; ic <= _e11; ++ic) {
    env_k_super(ic, i_wind_w_half) = env_k_fields(ic, i_wind_w);
  } }
  env_half_interp(k_full, k_half, max_points, cmpr, grid.height_full, &grid_k_super(1, i_height), &grid_half_super(1, i_height), fields.wind_w, ptr(virt_temp_half), &env_k_super(1, i_wind_w_half), ptr(env_half_super));
  compress(cmpr, &lb(1), &ub(1), &layer_mass(1, 1, k), ptr(layer_mass_work));
  for (int _i12 = 1; _i12 <= 3; ++_i12)
    lb(_i12) = grid.height_half.lb(_i12 - (1) + 1);
  for (int _i13 = 1; _i13 <= 3; ++_i13)
    ub(_i13) = grid.height_half.ub(_i13 - (1) + 1);
  compress(cmpr, &lb(1), &ub(1), &grid.height_half(grid.height_half.lb(1), grid.height_half.lb(2), k_half_other), ptr(height_work));
  { const int _e14 = cmpr.n_points;
  for (ic = 1; ic <= _e14; ++ic) {
    frac_level_step(ic) = (((grid_k_super(ic, i_height) - grid_half_super(ic, i_height))) / ((height_work(ic) - grid_half_super(ic, i_height))));
    layer_mass_step(ic) = (layer_mass_work(ic) * frac_level_step(ic));
  } }
  { const int _e15 = cmpr.n_points;
  for (ic = 1; ic <= _e15; ++ic) {
    index_ij(ic) = ((nx_full * ((cmpr.index_j(ic) - 1))) + cmpr.index_i(ic));
  } }
  { const int _e16 = cmpr.n_points;
  for (ic = 1; ic <= _e16; ++ic) {
    ij = index_ij(ic);
    sum_massflux_cmpr(ic) = sum_massflux(ij);
    delta_tv_cmpr(ic) = delta_tv(ij);
  } }
  return;
}

}  // namespace lfric::physics::cm
