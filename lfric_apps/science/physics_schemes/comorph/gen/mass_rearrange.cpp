// mass_rearrange (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/mass_rearrange.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/cmpr_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/mass_rearrange_calc.hpp"
#include "science/physics_schemes/comorph/gen/calc_pressure_incr_diag.hpp"

namespace lfric::physics::cm {

// mass_rearrange (mass_rearrange.f90 lines 34-412)
void mass_rearrange(int n_points_super, int n_fields_tot, int ij_first, int ij_last, int* index_ic_p, cmpr_type& cmpr_any, int* lb_p_p, int* ub_p_p, double* pressure_p, float* fields_k_super_p, double* layer_mass_p, int k, int* k2_p, float* layer_mass_k_p, float* layer_mass_k2_added_p, ragged_super_type* fields_cmpr_p, comorph_diags_type& comorph_diags) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::min_delta;
  V2<int> index_ic{index_ic_p, ij_first, (ij_last) - (ij_first) + 1, (k_bot_conv - 1), ((k_top_conv + 1)) - ((k_bot_conv - 1)) + 1};
  V1<int> lb_p{lb_p_p, 1};
  V1<int> ub_p{ub_p_p, 1};
  V3<double> pressure{pressure_p, lb_p(1), (ub_p(1)) - (lb_p(1)) + 1, lb_p(2), (ub_p(2)) - (lb_p(2)) + 1, lb_p(3), (ub_p(3)) - (lb_p(3)) + 1};
  V2<float> fields_k_super{fields_k_super_p, 1, (n_points_super), 1, (n_fields_tot)};
  V3<double> layer_mass{layer_mass_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V1<int> k2{k2_p, ij_first};
  V1<float> layer_mass_k{layer_mass_k_p, 1};
  V1<float> layer_mass_k2_added{layer_mass_k2_added_p, ij_first};
  V1<ragged_super_type> fields_cmpr{fields_cmpr_p, k_bot_conv};
  const std::string routinename = "MASS_REARRANGE";
  cmpr_type cmpr_add;
  [[maybe_unused]] int n_points_incr_k2 = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic_incr_k2(1, cmpr_any.n_points);
  [[maybe_unused]] A1<float> frac_k2_from_k(1, cmpr_any.n_points);
  [[maybe_unused]] A1<float> layer_mass_k2(1, cmpr_any.n_points);
  [[maybe_unused]] A1<float> pressure_k(1, cmpr_any.n_points);
  [[maybe_unused]] A1<float> pressure_k2(1, cmpr_any.n_points);
  [[maybe_unused]] A1<int> ij(1, cmpr_any.n_points);
  [[maybe_unused]] int ic_first = uninit_value<int>();
  [[maybe_unused]] float small_number = uninit_value<float>();
  std::string str1;
  std::string str2;
  [[maybe_unused]] A1<int> lb_d(1, 3);
  [[maybe_unused]] A1<int> ub_d(1, 3);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic_k2 = uninit_value<int>();
  [[maybe_unused]] int ic_incr = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  small_number = ((10.0f * std::sqrt(static_cast<float>(((k - k_bot_conv) + 1)))) * min_delta);
  { const int _e1 = cmpr_any.n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    i = cmpr_any.index_i(ic);
    j = cmpr_any.index_j(ic);
    ij(ic) = ((nx_full * ((j - 1))) + i);
  } }
  { const int _e2 = cmpr_any.n_points;
  for (ic = 1; ic <= _e2; ++ic) {
    if (((index_ic(ij(ic), k) > 0) && (index_ic(ij(ic), (k - 1)) == 0))) {
      k2(ij(ic)) = k;
      layer_mass_k2_added(ij(ic)) = zero;
    }
  } }
  cmpr_alloc(cmpr_add, cmpr_any.n_points);
  cmpr_copy(cmpr_any, cmpr_add);
  { const int _e3 = cmpr_add.n_points;
  for (ic = 1; ic <= _e3; ++ic) {
    i = cmpr_add.index_i(ic);
    j = cmpr_add.index_j(ic);
    layer_mass_k2(ic) = static_cast<float>(layer_mass(i, j, k2(ij(ic))));
    pressure_k(ic) = static_cast<float>(pressure(i, j, k));
    pressure_k2(ic) = static_cast<float>(pressure(i, j, k2(ij(ic))));
  } }
  fields_k_pressure_adjust(cmpr_add.n_points, n_points_super, n_fields_tot, ptr(pressure_k), ptr(pressure_k2), ptr(fields_k_super));
  mass_rearrange_calc(cmpr_add, n_points_incr_k2, ptr(index_ic_incr_k2), ij_first, ij_last, ptr(ij), ptr(layer_mass_k2), ptr(layer_mass_k2_added), ptr(layer_mass_k), ptr(frac_k2_from_k));
  { const int _e4 = n_fields_tot;
  for (i_field = 1; i_field <= _e4; ++i_field) {
    { const int _e5 = cmpr_add.n_points;
    for (ic = 1; ic <= _e5; ++ic) {
      ic_k2 = index_ic(ij(ic), k2(ij(ic)));
      fields_cmpr(k2(ij(ic))).super(ic_k2, i_field) = (fields_cmpr(k2(ij(ic))).super(ic_k2, i_field) + (fields_k_super(ic, i_field) * frac_k2_from_k(ic)));
    } }
  } }
  if (comorph_diags.pressure_incr_env.flag) {
    for (int _i6 = 1; _i6 <= 3; ++_i6)
      lb_d(_i6) = comorph_diags.pressure_incr_env.field_3d.lb(_i6 - (1) + 1);
    for (int _i7 = 1; _i7 <= 3; ++_i7)
      ub_d(_i7) = comorph_diags.pressure_incr_env.field_3d.ub(_i7 - (1) + 1);
    calc_pressure_incr_diag(cmpr_add, ptr(lb_p), ptr(ub_p), ptr(lb_d), ptr(ub_d), ij_first, ij_last, k, ptr(k2), ptr(ij), ptr(frac_k2_from_k), ptr(pressure), ptr(comorph_diags.pressure_incr_env.field_3d));
  }
  { while ((n_points_incr_k2 > 0)) {
    if ((n_points_incr_k2 < cmpr_add.n_points)) {
      ic_first = 0;
      { const int _e8 = n_points_incr_k2;
      for (ic_incr = 1; ic_incr <= _e8; ++ic_incr) {
        if ((!(index_ic_incr_k2(ic_incr) == ic_incr))) {
          ic_first = ic_incr;
          goto over_n_points_incr_k2_exit;
        }
      } }
      over_n_points_incr_k2_exit:;
      if ((!(ic_first == 0))) {
        { const int _e9 = n_points_incr_k2;
        for (ic_incr = ic_first; ic_incr <= _e9; ++ic_incr) {
          ic = index_ic_incr_k2(ic_incr);
          layer_mass_k(ic_incr) = layer_mass_k(ic);
          layer_mass_k2(ic_incr) = layer_mass_k2(ic);
          cmpr_add.index_i(ic_incr) = cmpr_add.index_i(ic);
          cmpr_add.index_j(ic_incr) = cmpr_add.index_j(ic);
          ij(ic_incr) = ij(ic);
          pressure_k2(ic_incr) = pressure_k2(ic);
        } }
        { const int _e10 = n_fields_tot;
        for (i_field = 1; i_field <= _e10; ++i_field) {
          { const int _e11 = n_points_incr_k2;
          for (ic_incr = ic_first; ic_incr <= _e11; ++ic_incr) {
            ic = index_ic_incr_k2(ic_incr);
            fields_k_super(ic_incr, i_field) = fields_k_super(ic, i_field);
          } }
        } }
      }
      cmpr_add.n_points = n_points_incr_k2;
    }
    { const int _e12 = cmpr_add.n_points;
    for (ic = 1; ic <= _e12; ++ic) {
      if ((index_ic(ij(ic), (k2(ij(ic)) + 1)) > 0)) {
        k2(ij(ic)) = (k2(ij(ic)) + 1);
        layer_mass_k2_added(ij(ic)) = zero;
      } else {
        if ((layer_mass_k(ic) > (small_number * layer_mass_k2(ic)))) {
          throw std::runtime_error("mass_rearrange: lines 314-338 not ported (not run in the BOMEX reference)");
        }
        layer_mass_k(ic) = zero;
        layer_mass_k2_added(ij(ic)) = zero;
      }
    } }
    { const int _e13 = cmpr_add.n_points;
    for (ic = 1; ic <= _e13; ++ic) {
      pressure_k(ic) = pressure_k2(ic);
    } }
    { const int _e14 = cmpr_add.n_points;
    for (ic = 1; ic <= _e14; ++ic) {
      i = cmpr_add.index_i(ic);
      j = cmpr_add.index_j(ic);
      layer_mass_k2(ic) = static_cast<float>(layer_mass(i, j, k2(ij(ic))));
      pressure_k2(ic) = static_cast<float>(pressure(i, j, k2(ij(ic))));
    } }
    fields_k_pressure_adjust(cmpr_add.n_points, n_points_super, n_fields_tot, ptr(pressure_k), ptr(pressure_k2), ptr(fields_k_super));
    mass_rearrange_calc(cmpr_add, n_points_incr_k2, ptr(index_ic_incr_k2), ij_first, ij_last, ptr(ij), ptr(layer_mass_k2), ptr(layer_mass_k2_added), ptr(layer_mass_k), ptr(frac_k2_from_k));
    { const int _e15 = n_fields_tot;
    for (i_field = 1; i_field <= _e15; ++i_field) {
      { const int _e16 = cmpr_add.n_points;
      for (ic = 1; ic <= _e16; ++ic) {
        ic_k2 = index_ic(ij(ic), k2(ij(ic)));
        fields_cmpr(k2(ij(ic))).super(ic_k2, i_field) = (fields_cmpr(k2(ij(ic))).super(ic_k2, i_field) + (fields_k_super(ic, i_field) * frac_k2_from_k(ic)));
      } }
    } }
    if (comorph_diags.pressure_incr_env.flag) {
      calc_pressure_incr_diag(cmpr_add, ptr(lb_p), ptr(ub_p), ptr(lb_d), ptr(ub_d), ij_first, ij_last, k, ptr(k2), ptr(ij), ptr(frac_k2_from_k), ptr(pressure), ptr(comorph_diags.pressure_incr_env.field_3d));
    }
  } }
  cmpr_dealloc(cmpr_add);
  return;
}

}  // namespace lfric::physics::cm
