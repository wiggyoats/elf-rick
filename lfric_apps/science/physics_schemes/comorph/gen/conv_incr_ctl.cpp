// conv_incr_ctl (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/conv_incr_ctl.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/compress.hpp"
#include "science/physics_schemes/comorph/gen/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/add_res_source.hpp"
#include "science/physics_schemes/comorph/gen/calc_virt_temp_dry.hpp"
#include "science/physics_schemes/comorph/gen/mass_rearrange.hpp"
#include "science/physics_schemes/comorph/gen/calc_diag_conv_cloud.hpp"
#include "science/physics_schemes/comorph/gen/decompress.hpp"
#include "science/physics_schemes/comorph/gen/diff_field.hpp"

namespace lfric::physics::cm {

// conv_incr_ctl (conv_incr_ctl.f90 lines 48-574)
void conv_incr_ctl(int n_updraft_layers, int n_dndraft_layers, int max_points, int ij_first, int ij_last, int n_fields_tot, cmpr_type* cmpr_any_p, V3<res_source_type> updraft_res_source_v, V3<res_source_type> updraft_fallback_res_source_v, V3<res_source_type> dndraft_res_source_v, V3<res_source_type> dndraft_fallback_res_source_v, int* lb_p_p, int* ub_p_p, double* pressure_p, double* layer_mass_p, fields_type& fields, cloudfracs_type& cloudfracs, comorph_diags_type& comorph_diags) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::n_updraft_types;
  using comorph_constants_mod::n_dndraft_types;
  using comorph_constants_mod::l_updraft_fallback;
  using comorph_constants_mod::l_dndraft_fallback;
  using comorph_constants_mod::l_column_mass_rearrange;
  using comorph_constants_mod::i_convcloud;
  using comorph_constants_mod::i_convcloud_none;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_cf_first;
  using fields_type_mod::i_cf_last;
  V1<cmpr_type> cmpr_any{cmpr_any_p, k_bot_conv};
  V3<res_source_type> updraft_res_source = rebase(updraft_res_source_v, 1, 1, 1);
  V3<res_source_type> updraft_fallback_res_source = rebase(updraft_fallback_res_source_v, 1, 1, 1);
  V3<res_source_type> dndraft_res_source = rebase(dndraft_res_source_v, 1, 1, 1);
  V3<res_source_type> dndraft_fallback_res_source = rebase(dndraft_fallback_res_source_v, 1, 1, 1);
  V1<int> lb_p{lb_p_p, 1};
  V1<int> ub_p{ub_p_p, 1};
  V3<double> pressure{pressure_p, lb_p(1), (ub_p(1)) - (lb_p(1)) + 1, lb_p(2), (ub_p(2)) - (lb_p(2)) + 1, lb_p(3), (ub_p(3)) - (lb_p(3)) + 1};
  V3<double> layer_mass{layer_mass_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  [[maybe_unused]] A2<float> fields_k_super(1, max_points, 1, n_fields_tot);
  [[maybe_unused]] A1<float> layer_mass_k(1, max_points);
  [[maybe_unused]] A1<float> virt_temp_dry(1, max_points);
  [[maybe_unused]] A1<ragged_super_type> fields_cmpr;
  [[maybe_unused]] A1<float> layer_mass_k2_added;
  [[maybe_unused]] A1<int> k2;
  [[maybe_unused]] lg l_reverse = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] A1<int> lb(1, 3);
  [[maybe_unused]] A1<int> ub(1, 3);
  [[maybe_unused]] A1<int> lb_f(1, 3);
  [[maybe_unused]] A1<int> ub_f(1, 3);
  [[maybe_unused]] A1<int> lb_d(1, 3);
  [[maybe_unused]] A1<int> ub_d(1, 3);
  [[maybe_unused]] A2<int> index_ic(ij_first, ij_last, (k_bot_conv - 1), (k_top_conv + 1));
  [[maybe_unused]] int n_points_res = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i_diag = uninit_value<int>();
  { const int _e1 = (k_top_conv + 1);
  for (k = (k_bot_conv - 1); k <= _e1; ++k) {
    { const int _e2 = ij_last;
    for (ij = ij_first; ij <= _e2; ++ij) {
      index_ic(ij, k) = 0;
    } }
  } }
  { const int _e3 = k_top_conv;
  for (k = k_bot_conv; k <= _e3; ++k) {
    { const int _e4 = cmpr_any(k).n_points;
    for (ic = 1; ic <= _e4; ++ic) {
      i = cmpr_any(k).index_i(ic);
      j = cmpr_any(k).index_j(ic);
      ij = ((nx_full * ((j - 1))) + i);
      index_ic(ij, k) = ic;
    } }
  } }
  fields_cmpr = A1<ragged_super_type>(k_bot_conv, k_top_conv);
  { const int _e5 = k_top_conv;
  for (k = k_bot_conv; k <= _e5; ++k) {
    if ((cmpr_any(k).n_points > 0)) {
      fields_cmpr(k).super = A2<float>(1, cmpr_any(k).n_points, 1, n_fields_tot);
    }
  } }
  if (l_column_mass_rearrange) {
    k2 = A1<int>(ij_first, ij_last);
    layer_mass_k2_added = A1<float>(ij_first, ij_last);
    { const int _e6 = ij_last;
    for (ij = ij_first; ij <= _e6; ++ij) {
      k2(ij) = 0;
      layer_mass_k2_added(ij) = zero;
    } }
    { const int _e7 = k_top_conv;
    for (k = k_bot_conv; k <= _e7; ++k) {
      if ((cmpr_any(k).n_points > 0)) {
        { const int _e8 = n_fields_tot;
        for (i_field = 1; i_field <= _e8; ++i_field) {
          { const int _e9 = cmpr_any(k).n_points;
          for (ic = 1; ic <= _e9; ++ic) {
            fields_cmpr(k).super(ic, i_field) = zero;
          } }
        } }
      }
    } }
  }
  if ((comorph_diags.fields_incr.n_diags > 0)) {
    throw std::runtime_error("conv_incr_ctl: lines 261-276 not ported (not run in the BOMEX reference)");
  }
  { const int _e10 = k_top_conv;
  for (k = k_bot_conv; k <= _e10; ++k) {
    if ((cmpr_any(k).n_points > 0)) {
      { const int _e11 = n_fields_tot;
      for (i_field = 1; i_field <= _e11; ++i_field) {
        for (int _i12 = 1; _i12 <= 3; ++_i12)
          lb(_i12) = fields.list(i_field).pt.lb(_i12 - (1) + 1);
        for (int _i13 = 1; _i13 <= 3; ++_i13)
          ub(_i13) = fields.list(i_field).pt.ub(_i13 - (1) + 1);
        compress(cmpr_any(k), &lb(1), &ub(1), &fields.list(i_field).pt(fields.list(i_field).pt.lb(1), fields.list(i_field).pt.lb(2), k), &fields_k_super(1, i_field));
      } }
      lb(1 + 0) = 1;
      lb(1 + 1) = 1;
      lb(1 + 2) = k_bot_conv;
      ub(1 + 0) = nx_full;
      ub(1 + 1) = ny_full;
      ub(1 + 2) = k_top_conv;
      compress(cmpr_any(k), &lb(1), &ub(1), &layer_mass(1, 1, k), ptr(layer_mass_k));
      l_reverse = false;
      fields_k_conserved_vars(cmpr_any(k).n_points, max_points, n_fields_tot, l_reverse, ptr(fields_k_super));
      { const int _e16 = n_fields_tot;
      for (i_field = 1; i_field <= _e16; ++i_field) {
        { const int _e17 = cmpr_any(k).n_points;
        for (ic = 1; ic <= _e17; ++ic) {
          fields_k_super(ic, i_field) = (fields_k_super(ic, i_field) * layer_mass_k(ic));
        } }
      } }
      if (((n_updraft_types > 0) && (n_updraft_layers > 0))) {
        { const int _e18 = n_updraft_layers;
        for (i_layr = 1; i_layr <= _e18; ++i_layr) {
          { const int _e19 = n_updraft_types;
          for (i_type = 1; i_type <= _e19; ++i_type) {
            if ((updraft_res_source(i_type, i_layr, k).cmpr.n_points > 0)) {
              n_points_res = updraft_res_source(i_type, i_layr, k).cmpr.index_i.size();
              add_res_source(max_points, n_points_res, n_fields_tot, ij_first, ij_last, &index_ic(ij_first, k), updraft_res_source(i_type, i_layr, k).cmpr, ptr(updraft_res_source(i_type, i_layr, k).res_super), ptr(updraft_res_source(i_type, i_layr, k).fields_super), ptr(fields_k_super), ptr(layer_mass_k));
            }
            if (l_updraft_fallback) {
              if ((updraft_fallback_res_source(i_type, i_layr, k).cmpr.n_points > 0)) {
                n_points_res = updraft_fallback_res_source(i_type, i_layr, k).cmpr.index_i.size();
                add_res_source(max_points, n_points_res, n_fields_tot, ij_first, ij_last, &index_ic(ij_first, k), updraft_fallback_res_source(i_type, i_layr, k).cmpr, ptr(updraft_fallback_res_source(i_type, i_layr, k).res_super), ptr(updraft_fallback_res_source(i_type, i_layr, k).fields_super), ptr(fields_k_super), ptr(layer_mass_k));
              }
            }
          } }
        } }
      }
      if (((n_dndraft_types > 0) && (n_dndraft_layers > 0))) {
        { const int _e20 = n_dndraft_layers;
        for (i_layr = 1; i_layr <= _e20; ++i_layr) {
          { const int _e21 = n_dndraft_types;
          for (i_type = 1; i_type <= _e21; ++i_type) {
            if ((dndraft_res_source(i_type, i_layr, k).cmpr.n_points > 0)) {
              n_points_res = dndraft_res_source(i_type, i_layr, k).cmpr.index_i.size();
              add_res_source(max_points, n_points_res, n_fields_tot, ij_first, ij_last, &index_ic(ij_first, k), dndraft_res_source(i_type, i_layr, k).cmpr, ptr(dndraft_res_source(i_type, i_layr, k).res_super), ptr(dndraft_res_source(i_type, i_layr, k).fields_super), ptr(fields_k_super), ptr(layer_mass_k));
            }
            if (l_dndraft_fallback) {
              if ((dndraft_fallback_res_source(i_type, i_layr, k).cmpr.n_points > 0)) {
                n_points_res = dndraft_fallback_res_source(i_type, i_layr, k).cmpr.index_i.size();
                add_res_source(max_points, n_points_res, n_fields_tot, ij_first, ij_last, &index_ic(ij_first, k), dndraft_fallback_res_source(i_type, i_layr, k).cmpr, ptr(dndraft_fallback_res_source(i_type, i_layr, k).res_super), ptr(dndraft_fallback_res_source(i_type, i_layr, k).fields_super), ptr(fields_k_super), ptr(layer_mass_k));
              }
            }
          } }
        } }
      }
      { const int _e22 = n_fields_tot;
      for (i_field = 1; i_field <= _e22; ++i_field) {
        { const int _e23 = cmpr_any(k).n_points;
        for (ic = 1; ic <= _e23; ++ic) {
          fields_k_super(ic, i_field) = (fields_k_super(ic, i_field) / layer_mass_k(ic));
        } }
      } }
      if ((i_cf_last > 0)) {
        calc_virt_temp_dry(cmpr_any(k).n_points, &fields_k_super(1, i_temperature), &fields_k_super(1, i_q_vap), ptr(virt_temp_dry));
        { const int _e24 = i_cf_last;
        for (i_field = i_cf_first; i_field <= _e24; ++i_field) {
          { const int _e25 = cmpr_any(k).n_points;
          for (ic = 1; ic <= _e25; ++ic) {
            fields_k_super(ic, i_field) = fmin2(fmax2(fields_k_super(ic, i_field), zero), virt_temp_dry(ic));
          } }
        } }
      }
      if (l_column_mass_rearrange) {
        mass_rearrange(max_points, n_fields_tot, ij_first, ij_last, ptr(index_ic), cmpr_any(k), ptr(lb_p), ptr(ub_p), ptr(pressure), ptr(fields_k_super), ptr(layer_mass), k, ptr(k2), ptr(layer_mass_k), ptr(layer_mass_k2_added), ptr(fields_cmpr), comorph_diags);
      } else {
        { const int _e26 = n_fields_tot;
        for (i_field = 1; i_field <= _e26; ++i_field) {
          { const int _e27 = cmpr_any(k).n_points;
          for (ic = 1; ic <= _e27; ++ic) {
            fields_cmpr(k).super(ic, i_field) = fields_k_super(ic, i_field);
          } }
        } }
      }
    }
  } }
  { const int _e28 = k_top_conv;
  for (k = k_bot_conv; k <= _e28; ++k) {
    if ((cmpr_any(k).n_points > 0)) {
      l_reverse = true;
      fields_k_conserved_vars(cmpr_any(k).n_points, cmpr_any(k).n_points, n_fields_tot, l_reverse, ptr(fields_cmpr(k).super));
      if ((i_convcloud > i_convcloud_none)) {
        calc_diag_conv_cloud(n_updraft_layers, n_dndraft_layers, cmpr_any(k).n_points, n_fields_tot, ptr(cmpr_any), k, ij_first, ij_last, ptr(index_ic), updraft_res_source.view(), updraft_fallback_res_source.view(), dndraft_res_source.view(), dndraft_fallback_res_source.view(), ptr(lb_p), ptr(ub_p), ptr(pressure), ptr(fields_cmpr(k).super), cloudfracs);
      }
      { const int _e29 = n_fields_tot;
      for (i_field = 1; i_field <= _e29; ++i_field) {
        for (int _i30 = 1; _i30 <= 3; ++_i30)
          lb(_i30) = fields.list(i_field).pt.lb(_i30 - (1) + 1);
        for (int _i31 = 1; _i31 <= 3; ++_i31)
          ub(_i31) = fields.list(i_field).pt.ub(_i31 - (1) + 1);
        decompress(cmpr_any(k), &fields_cmpr(k).super(fields_cmpr(k).super.lb(1), i_field), &lb(1), &ub(1), &fields.list(i_field).pt(fields.list(i_field).pt.lb(1), fields.list(i_field).pt.lb(2), k));
      } }
    }
  } }
  if ((i_convcloud > i_convcloud_none)) {
    { const int _e32 = k_top_conv;
    for (k = k_bot_conv; k <= _e32; ++k) {
      zero_diag_conv_cloud(ij_first, ij_last, k, ptr(cmpr_any), cloudfracs);
    } }
  }
  if ((comorph_diags.fields_incr.n_diags > 0)) {
    throw std::runtime_error("conv_incr_ctl: lines 527-543 not ported (not run in the BOMEX reference)");
  }
  if ((comorph_diags.pressure_incr_env.flag && l_column_mass_rearrange)) {
    for (int _i33 = 1; _i33 <= 3; ++_i33)
      lb_d(_i33) = comorph_diags.pressure_incr_env.field_3d.lb(_i33 - (1) + 1);
    for (int _i34 = 1; _i34 <= 3; ++_i34)
      ub_d(_i34) = comorph_diags.pressure_incr_env.field_3d.ub(_i34 - (1) + 1);
    { const int _e35 = k_top_conv;
    for (k = k_bot_conv; k <= _e35; ++k) {
      if ((cmpr_any(k).n_points > 0)) {
        diff_field_cmpr(cmpr_any(k), &lb_p(1), &ub_p(1), &pressure(lb_p(1), lb_p(2), k), &lb_d(1), &ub_d(1), &comorph_diags.pressure_incr_env.field_3d(comorph_diags.pressure_incr_env.field_3d.lb(1), comorph_diags.pressure_incr_env.field_3d.lb(2), k));
      }
    } }
  }
  if (l_column_mass_rearrange) {
    layer_mass_k2_added = decltype(layer_mass_k2_added)();
    k2 = decltype(k2)();
  }
  fields_cmpr = decltype(fields_cmpr)();
  return;
}

}  // namespace lfric::physics::cm
