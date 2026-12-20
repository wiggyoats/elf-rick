// calc_delta_tv (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_delta_tv.hpp"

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
#include "science/physics_schemes/comorph/gen/compress.hpp"
#include "science/physics_schemes/comorph/gen/grid_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/dry_adiabat.hpp"

namespace lfric::physics::cm {

// calc_delta_tv (calc_delta_tv.f90 lines 29-244)
void calc_delta_tv(lg l_kpdk, cmpr_type& cmpr, int k, int k_next, int dk, int ij_first, int ij_last, double* virt_temp_p, double* layer_mass_p, grid_type& grid, fields_type& fields, float* delta_tv_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using grid_type_mod::n_grid;
  using grid_type_mod::i_height;
  using grid_type_mod::i_pressure;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_qc_first;
  using fields_type_mod::i_qc_last;
  using fields_type_mod::field_positive;
  V3<double> virt_temp{virt_temp_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<double> layer_mass{layer_mass_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V1<float> delta_tv{delta_tv_p, ij_first};
  [[maybe_unused]] A1<float> layer_mass_k(1, cmpr.n_points);
  [[maybe_unused]] A1<float> height_work(1, cmpr.n_points);
  [[maybe_unused]] A2<float> grid_1(1, cmpr.n_points, 1, n_grid);
  [[maybe_unused]] A2<float> grid_2(1, cmpr.n_points, 1, n_grid);
  [[maybe_unused]] A1<float> virt_temp_1(1, cmpr.n_points);
  [[maybe_unused]] A1<float> virt_temp_2(1, cmpr.n_points);
  [[maybe_unused]] A2<float> fields_k(1, cmpr.n_points, i_temperature, i_qc_last);
  [[maybe_unused]] A1<float> frac_level_step(1, cmpr.n_points);
  [[maybe_unused]] A1<float> delta_tv_cmpr(1, cmpr.n_points);
  [[maybe_unused]] float interp = uninit_value<float>();
  [[maybe_unused]] A1<int> lb(1, 3);
  [[maybe_unused]] A1<int> ub(1, 3);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  lb(1 + 0) = 1;
  lb(1 + 1) = 1;
  lb(1 + 2) = 1;
  ub(1 + 0) = nx_full;
  ub(1 + 1) = ny_full;
  ub(1 + 2) = 1;
  compress(cmpr, &lb(1), &ub(1), &layer_mass(1, 1, k), ptr(layer_mass_k));
  { const int _e3 = i_qc_last;
  for (i_field = i_temperature; i_field <= _e3; ++i_field) {
    for (int _i4 = 1; _i4 <= 3; ++_i4)
      lb(_i4) = fields.list(i_field).pt.lb(_i4 - (1) + 1);
    for (int _i5 = 1; _i5 <= 3; ++_i5)
      ub(_i5) = fields.list(i_field).pt.ub(_i5 - (1) + 1);
    compress(cmpr, &lb(1), &ub(1), &fields.list(i_field).pt(fields.list(i_field).pt.lb(1), fields.list(i_field).pt.lb(2), k), &fields_k(1, i_field));
    if (field_positive(i_field)) {
      { const int _e6 = cmpr.n_points;
      for (ic = 1; ic <= _e6; ++ic) {
        fields_k(ic, i_field) = fmax2(fields_k(ic, i_field), zero);
      } }
    }
  } }
  if (l_kpdk) {
    grid_compress(grid, cmpr, &k, cm_tmp(grid_1.view()), &k_next, cm_tmp(grid_2.view()));
    for (int _i7 = 1; _i7 <= 3; ++_i7)
      lb(_i7) = grid.height_half.lb(_i7 - (1) + 1);
    for (int _i8 = 1; _i8 <= 3; ++_i8)
      ub(_i8) = grid.height_half.ub(_i8 - (1) + 1);
    compress(cmpr, &lb(1), &ub(1), &grid.height_half(grid.height_half.lb(1), grid.height_half.lb(2), (k_next - dk)), ptr(height_work));
    { const int _e9 = cmpr.n_points;
    for (ic = 1; ic <= _e9; ++ic) {
      frac_level_step(ic) = (((grid_2(ic, i_height) - grid_1(ic, i_height))) / ((grid_2(ic, i_height) - height_work(ic))));
    } }
    lb(1 + 0) = 1;
    lb(1 + 1) = 1;
    lb(1 + 2) = k_bot_conv;
    ub(1 + 0) = nx_full;
    ub(1 + 1) = ny_full;
    ub(1 + 2) = k_top_conv;
    compress(cmpr, &lb(1), &ub(1), &virt_temp(1, 1, k), ptr(virt_temp_1));
    compress(cmpr, &lb(1), &ub(1), &virt_temp(1, 1, (k + dk)), ptr(virt_temp_2));
    for (int _i12 = 1; _i12 <= 3; ++_i12)
      lb(_i12) = grid.height_full.lb(_i12 - (1) + 1);
    for (int _i13 = 1; _i13 <= 3; ++_i13)
      ub(_i13) = grid.height_full.ub(_i13 - (1) + 1);
    compress(cmpr, &lb(1), &ub(1), &grid.height_full(grid.height_full.lb(1), grid.height_full.lb(2), (k + dk)), ptr(height_work));
    { const int _e14 = cmpr.n_points;
    for (ic = 1; ic <= _e14; ++ic) {
      interp = (((grid_2(ic, i_height) - grid_1(ic, i_height))) / ((height_work(ic) - grid_1(ic, i_height))));
      virt_temp_2(ic) = ((((one - interp)) * virt_temp_1(ic)) + (interp * virt_temp_2(ic)));
    } }
  } else {
    grid_compress(grid, cmpr, &k, cm_tmp(grid_2.view()), cm_tmp((k_next - dk)), cm_tmp(grid_1.view()));
    for (int _i15 = 1; _i15 <= 3; ++_i15)
      lb(_i15) = grid.height_half.lb(_i15 - (1) + 1);
    for (int _i16 = 1; _i16 <= 3; ++_i16)
      ub(_i16) = grid.height_half.ub(_i16 - (1) + 1);
    compress(cmpr, &lb(1), &ub(1), &grid.height_half(grid.height_half.lb(1), grid.height_half.lb(2), k_next), ptr(height_work));
    { const int _e17 = cmpr.n_points;
    for (ic = 1; ic <= _e17; ++ic) {
      frac_level_step(ic) = (((grid_2(ic, i_height) - grid_1(ic, i_height))) / ((height_work(ic) - grid_1(ic, i_height))));
    } }
    lb(1 + 0) = 1;
    lb(1 + 1) = 1;
    lb(1 + 2) = k_bot_conv;
    ub(1 + 0) = nx_full;
    ub(1 + 1) = ny_full;
    ub(1 + 2) = k_top_conv;
    compress(cmpr, &lb(1), &ub(1), &virt_temp(1, 1, k), ptr(virt_temp_2));
    compress(cmpr, &lb(1), &ub(1), &virt_temp(1, 1, (k - dk)), ptr(virt_temp_1));
    for (int _i20 = 1; _i20 <= 3; ++_i20)
      lb(_i20) = grid.height_full.lb(_i20 - (1) + 1);
    for (int _i21 = 1; _i21 <= 3; ++_i21)
      ub(_i21) = grid.height_full.ub(_i21 - (1) + 1);
    compress(cmpr, &lb(1), &ub(1), &grid.height_full(grid.height_full.lb(1), grid.height_full.lb(2), (k - dk)), ptr(height_work));
    { const int _e22 = cmpr.n_points;
    for (ic = 1; ic <= _e22; ++ic) {
      interp = (((grid_1(ic, i_height) - grid_2(ic, i_height))) / ((height_work(ic) - grid_2(ic, i_height))));
      virt_temp_1(ic) = ((((one - interp)) * virt_temp_2(ic)) + (interp * virt_temp_1(ic)));
    } }
  }
  { const int _e23 = cmpr.n_points;
  for (ic = 1; ic <= _e23; ++ic) {
    layer_mass_k(ic) = (layer_mass_k(ic) * frac_level_step(ic));
  } }
  dry_adiabat(cmpr.n_points, cmpr.n_points, &grid_2(1, i_pressure), &grid_1(1, i_pressure), &fields_k(1, i_q_vap), &fields_k(1, i_qc_first), ptr(virt_temp_2));
  { const int _e24 = cmpr.n_points;
  for (ic = 1; ic <= _e24; ++ic) {
    delta_tv_cmpr(ic) = (((virt_temp_2(ic) - virt_temp_1(ic))) / layer_mass_k(ic));
  } }
  { const int _e25 = cmpr.n_points;
  for (ic = 1; ic <= _e25; ++ic) {
    ij = (cmpr.index_i(ic) + (nx_full * ((cmpr.index_j(ic) - 1))));
    delta_tv(ij) = delta_tv_cmpr(ic);
  } }
  return;
}

}  // namespace lfric::physics::cm
