// conv_closure_ctl (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/conv_closure_ctl.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_2d_mod.hpp"
#include "science/physics_schemes/comorph/gen/cfl_limit_indep.hpp"
#include "science/physics_schemes/comorph/gen/cfl_limit_sum_ent.hpp"
#include "science/physics_schemes/comorph/gen/cfl_limit_scaling.hpp"
#include "science/physics_schemes/comorph/gen/apply_scaling.hpp"
#include "science/physics_schemes/comorph/gen/fields_2d_mod.hpp"
#include "science/physics_schemes/comorph/gen/draft_diags_type_mod.hpp"

namespace lfric::physics::cm {

// conv_closure_ctl (conv_closure_ctl.f90 lines 30-695)
void conv_closure_ctl(int n_updraft_layers, int n_dndraft_layers, int ij_first, int ij_last, int n_fields_tot, cmpr_type* cmpr_any_p, double* layer_mass_p, fields_type& fields_np1, V3<parcel_type> updraft_fallback_par_gen_v, V3<parcel_type> dndraft_fallback_par_gen_v, V3<res_source_type> updraft_res_source_v, V3<res_source_type> updraft_fallback_res_source_v, V3<res_source_type> dndraft_res_source_v, V3<res_source_type> dndraft_fallback_res_source_v, float* updraft_fields_2d_p, float* dndraft_fields_2d_p, comorph_diags_type& comorph_diags, draft_diags_super_type& updraft_diags_super, draft_diags_super_type& updraft_fallback_diags_super, draft_diags_super_type& dndraft_diags_super, draft_diags_super_type& dndraft_fallback_diags_super) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::n_updraft_types;
  using comorph_constants_mod::n_dndraft_types;
  using comorph_constants_mod::l_updraft_fallback;
  using comorph_constants_mod::l_dndraft_fallback;
  using comorph_constants_mod::comorph_timestep;
  using comorph_constants_mod::max_cfl;
  using comorph_constants_mod::sqrt_min_float;
  using comorph_constants_mod::i_cfl_closure;
  using comorph_constants_mod::i_cfl_closure_mass;
  using comorph_constants_mod::i_cfl_closure_mass_q;
  using parcel_type_mod::i_massflux_d;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_qc_last;
  using fields_2d_mod::n_fields_2d;
  V1<cmpr_type> cmpr_any{cmpr_any_p, k_bot_conv};
  V3<double> layer_mass{layer_mass_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<parcel_type> updraft_fallback_par_gen = rebase(updraft_fallback_par_gen_v, 1, 1, 1);
  V3<parcel_type> dndraft_fallback_par_gen = rebase(dndraft_fallback_par_gen_v, 1, 1, 1);
  V3<res_source_type> updraft_res_source = rebase(updraft_res_source_v, 1, 1, 1);
  V3<res_source_type> updraft_fallback_res_source = rebase(updraft_fallback_res_source_v, 1, 1, 1);
  V3<res_source_type> dndraft_res_source = rebase(dndraft_res_source_v, 1, 1, 1);
  V3<res_source_type> dndraft_fallback_res_source = rebase(dndraft_fallback_res_source_v, 1, 1, 1);
  V4<float> updraft_fields_2d{updraft_fields_2d_p, ij_first, (ij_last) - (ij_first) + 1, 1, (n_fields_2d), 1, (n_updraft_types), 1, (n_updraft_layers)};
  V4<float> dndraft_fields_2d{dndraft_fields_2d_p, ij_first, (ij_last) - (ij_first) + 1, 1, (n_fields_2d), 1, (n_dndraft_types), 1, (n_dndraft_layers)};
  [[maybe_unused]] A3<float> updraft_scaling(ij_first, ij_last, 1, n_updraft_types, 1, n_updraft_layers);
  [[maybe_unused]] A3<float> dndraft_scaling(ij_first, ij_last, 1, n_dndraft_types, 1, n_dndraft_layers);
  [[maybe_unused]] A3<float> updraft_cfl_scaling(ij_first, ij_last, 1, n_updraft_types, 1, n_updraft_layers);
  [[maybe_unused]] A3<float> dndraft_cfl_scaling(ij_first, ij_last, 1, n_dndraft_types, 1, n_dndraft_layers);
  [[maybe_unused]] A1<ragged_array_type> cfl_scaling;
  [[maybe_unused]] A1<float> sum_ent_k(ij_first, ij_last);
  [[maybe_unused]] A2<float> sum_res_source_q_k(ij_first, ij_last, i_q_vap, i_qc_last);
  [[maybe_unused]] A1<float> layer_mass_cmpr(ij_first, ij_last);
  [[maybe_unused]] float q_cmpr = uninit_value<float>();
  [[maybe_unused]] float q_removed = uninit_value<float>();
  [[maybe_unused]] float q_available = uninit_value<float>();
  [[maybe_unused]] int n_points_res = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic_k(ij_first, ij_last);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  if (((n_updraft_types > 0) && (n_updraft_layers > 0))) {
    { const int _e1 = n_updraft_layers;
    for (i_layr = 1; i_layr <= _e1; ++i_layr) {
      { const int _e2 = n_updraft_types;
      for (i_type = 1; i_type <= _e2; ++i_type) {
        { const int _e3 = ij_last;
        for (ij = ij_first; ij <= _e3; ++ij) {
          updraft_scaling(ij, i_type, i_layr) = one;
        } }
      } }
    } }
  }
  if (((n_dndraft_types > 0) && (n_dndraft_layers > 0))) {
    { const int _e4 = n_dndraft_layers;
    for (i_layr = 1; i_layr <= _e4; ++i_layr) {
      { const int _e5 = n_dndraft_types;
      for (i_type = 1; i_type <= _e5; ++i_type) {
        { const int _e6 = ij_last;
        for (ij = ij_first; ij <= _e6; ++ij) {
          dndraft_scaling(ij, i_type, i_layr) = one;
        } }
      } }
    } }
  }
  if (((i_cfl_closure == i_cfl_closure_mass) || (i_cfl_closure == i_cfl_closure_mass_q))) {
    if (((n_updraft_types > 0) && (n_updraft_layers > 0))) {
      if (l_updraft_fallback) {
        cfl_limit_indep_fallback(n_updraft_types, n_updraft_layers, ij_first, ij_last, ptr(cmpr_any), ptr(layer_mass), fields_np1, ptr(updraft_res_source), ptr(updraft_fallback_res_source), ptr(updraft_fallback_par_gen), ptr(updraft_scaling));
      } else {
        cfl_limit_indep(n_updraft_types, n_updraft_layers, ij_first, ij_last, ptr(cmpr_any), ptr(layer_mass), fields_np1, ptr(updraft_res_source), ptr(updraft_scaling));
      }
    }
    if (((n_dndraft_types > 0) && (n_dndraft_layers > 0))) {
      if (l_dndraft_fallback) {
        cfl_limit_indep_fallback(n_dndraft_types, n_dndraft_layers, ij_first, ij_last, ptr(cmpr_any), ptr(layer_mass), fields_np1, ptr(dndraft_res_source), ptr(dndraft_fallback_res_source), ptr(dndraft_fallback_par_gen), ptr(dndraft_scaling));
      } else {
        cfl_limit_indep(n_dndraft_types, n_dndraft_layers, ij_first, ij_last, ptr(cmpr_any), ptr(layer_mass), fields_np1, ptr(dndraft_res_source), ptr(dndraft_scaling));
      }
    }
    cfl_scaling = A1<ragged_array_type>(k_bot_conv, k_top_conv);
    { const int _e7 = k_top_conv;
    for (k = k_bot_conv; k <= _e7; ++k) {
      if ((cmpr_any(k).n_points > 0)) cfl_scaling(k).f = A1<float>(1, cmpr_any(k).n_points);
    } }
    { const int _e8 = ij_last;
    for (ij = ij_first; ij <= _e8; ++ij) {
      sum_ent_k(ij) = zero;
    } }
    if ((i_cfl_closure == i_cfl_closure_mass_q)) {
      { const int _e9 = i_qc_last;
      for (i_field = i_q_vap; i_field <= _e9; ++i_field) {
        { const int _e10 = ij_last;
        for (ij = ij_first; ij <= _e10; ++ij) {
          sum_res_source_q_k(ij, i_field) = zero;
        } }
      } }
    }
    { const int _e11 = k_top_conv;
    for (k = k_bot_conv; k <= _e11; ++k) {
      if ((cmpr_any(k).n_points > 0)) {
        if (((n_updraft_types > 0) && (n_updraft_layers > 0))) {
          { const int _e12 = n_updraft_layers;
          for (i_layr = 1; i_layr <= _e12; ++i_layr) {
            { const int _e13 = n_updraft_types;
            for (i_type = 1; i_type <= _e13; ++i_type) {
              if ((updraft_res_source(i_type, i_layr, k).cmpr.n_points > 0)) {
                n_points_res = updraft_res_source(i_type, i_layr, k).cmpr.index_i.size();
                cfl_limit_sum_ent(ij_first, ij_last, n_points_res, n_fields_tot, &updraft_scaling(ij_first, i_type, i_layr), updraft_res_source(i_type, i_layr, k).cmpr, ptr(updraft_res_source(i_type, i_layr, k).res_super), ptr(updraft_res_source(i_type, i_layr, k).fields_super), ptr(sum_ent_k), ptr(sum_res_source_q_k));
              }
              if (l_updraft_fallback) {
                if ((updraft_fallback_res_source(i_type, i_layr, k).cmpr.n_points > 0)) {
                  n_points_res = updraft_fallback_res_source(i_type, i_layr, k).cmpr.index_i.size();
                  cfl_limit_sum_ent(ij_first, ij_last, n_points_res, n_fields_tot, &updraft_scaling(ij_first, i_type, i_layr), updraft_fallback_res_source(i_type, i_layr, k).cmpr, ptr(updraft_fallback_res_source(i_type, i_layr, k).res_super), ptr(updraft_fallback_res_source(i_type, i_layr, k).fields_super), ptr(sum_ent_k), ptr(sum_res_source_q_k));
                  if ((updraft_fallback_par_gen(i_type, i_layr, k).cmpr.n_points > 0)) {
                    { const int _e14 = updraft_fallback_par_gen(i_type, i_layr, k).cmpr.n_points;
                    for (ic = 1; ic <= _e14; ++ic) {
                      i = updraft_fallback_par_gen(i_type, i_layr, k).cmpr.index_i(ic);
                      j = updraft_fallback_par_gen(i_type, i_layr, k).cmpr.index_j(ic);
                      ij = ((nx_full * ((j - 1))) + i);
                      sum_ent_k(ij) = (sum_ent_k(ij) - (updraft_fallback_par_gen(i_type, i_layr, k).par_super(ic, i_massflux_d) * updraft_scaling(ij, i_type, i_layr)));
                    } }
                  }
                }
              }
            } }
          } }
        }
        if (((n_dndraft_types > 0) && (n_dndraft_layers > 0))) {
          { const int _e15 = n_dndraft_layers;
          for (i_layr = 1; i_layr <= _e15; ++i_layr) {
            { const int _e16 = n_dndraft_types;
            for (i_type = 1; i_type <= _e16; ++i_type) {
              if ((dndraft_res_source(i_type, i_layr, k).cmpr.n_points > 0)) {
                n_points_res = dndraft_res_source(i_type, i_layr, k).cmpr.index_i.size();
                cfl_limit_sum_ent(ij_first, ij_last, n_points_res, n_fields_tot, &dndraft_scaling(ij_first, i_type, i_layr), dndraft_res_source(i_type, i_layr, k).cmpr, ptr(dndraft_res_source(i_type, i_layr, k).res_super), ptr(dndraft_res_source(i_type, i_layr, k).fields_super), ptr(sum_ent_k), ptr(sum_res_source_q_k));
              }
              if (l_dndraft_fallback) {
                if ((dndraft_fallback_res_source(i_type, i_layr, k).cmpr.n_points > 0)) {
                  n_points_res = dndraft_fallback_res_source(i_type, i_layr, k).cmpr.index_i.size();
                  cfl_limit_sum_ent(ij_first, ij_last, n_points_res, n_fields_tot, &dndraft_scaling(ij_first, i_type, i_layr), dndraft_fallback_res_source(i_type, i_layr, k).cmpr, ptr(dndraft_fallback_res_source(i_type, i_layr, k).res_super), ptr(dndraft_fallback_res_source(i_type, i_layr, k).fields_super), ptr(sum_ent_k), ptr(sum_res_source_q_k));
                  if ((dndraft_fallback_par_gen(i_type, i_layr, k).cmpr.n_points > 0)) {
                    { const int _e17 = dndraft_fallback_par_gen(i_type, i_layr, k).cmpr.n_points;
                    for (ic = 1; ic <= _e17; ++ic) {
                      i = dndraft_fallback_par_gen(i_type, i_layr, k).cmpr.index_i(ic);
                      j = dndraft_fallback_par_gen(i_type, i_layr, k).cmpr.index_j(ic);
                      ij = ((nx_full * ((j - 1))) + i);
                      sum_ent_k(ij) = (sum_ent_k(ij) - (dndraft_fallback_par_gen(i_type, i_layr, k).par_super(ic, i_massflux_d) * dndraft_scaling(ij, i_type, i_layr)));
                    } }
                  }
                }
              }
            } }
          } }
        }
        { const int _e18 = cmpr_any(k).n_points;
        for (ic = 1; ic <= _e18; ++ic) {
          i = cmpr_any(k).index_i(ic);
          j = cmpr_any(k).index_j(ic);
          ij = ((nx_full * ((j - 1))) + i);
          layer_mass_cmpr(ij) = static_cast<float>(layer_mass(i, j, k));
        } }
        { const int _e19 = cmpr_any(k).n_points;
        for (ic = 1; ic <= _e19; ++ic) {
          i = cmpr_any(k).index_i(ic);
          j = cmpr_any(k).index_j(ic);
          ij = ((nx_full * ((j - 1))) + i);
          cfl_scaling(k).f(ic) = fmin2(one, ((max_cfl * layer_mass_cmpr(ij)) / ((comorph_timestep * fmax2(sum_ent_k(ij), sqrt_min_float)))));
          sum_ent_k(ij) = zero;
        } }
        if ((i_cfl_closure == i_cfl_closure_mass_q)) {
          { const int _e20 = i_qc_last;
          for (i_field = i_q_vap; i_field <= _e20; ++i_field) {
            { const int _e21 = cmpr_any(k).n_points;
            for (ic = 1; ic <= _e21; ++ic) {
              i = cmpr_any(k).index_i(ic);
              j = cmpr_any(k).index_j(ic);
              ij = ((nx_full * ((j - 1))) + i);
              if ((sum_res_source_q_k(ij, i_field) < zero)) {
                q_cmpr = fmax2(static_cast<float>(fields_np1.list(i_field).pt(i, j, k)), zero);
                q_removed = (-(comorph_timestep * sum_res_source_q_k(ij, i_field)));
                q_available = ((max_cfl * q_cmpr) * layer_mass_cmpr(ij));
                if ((q_removed > q_available)) {
                  cfl_scaling(k).f(ic) = fmin2(cfl_scaling(k).f(ic), (q_available / q_removed));
                }
              }
              sum_res_source_q_k(ij, i_field) = zero;
            } }
          } }
        }
      }
    } }
    if (((n_updraft_types > 0) && (n_updraft_layers > 0))) {
      { const int _e22 = n_updraft_layers;
      for (i_layr = 1; i_layr <= _e22; ++i_layr) {
        { const int _e23 = n_updraft_types;
        for (i_type = 1; i_type <= _e23; ++i_type) {
          { const int _e24 = ij_last;
          for (ij = ij_first; ij <= _e24; ++ij) {
            updraft_cfl_scaling(ij, i_type, i_layr) = one;
          } }
        } }
      } }
    }
    if (((n_dndraft_types > 0) && (n_dndraft_layers > 0))) {
      { const int _e25 = n_dndraft_layers;
      for (i_layr = 1; i_layr <= _e25; ++i_layr) {
        { const int _e26 = n_dndraft_types;
        for (i_type = 1; i_type <= _e26; ++i_type) {
          { const int _e27 = ij_last;
          for (ij = ij_first; ij <= _e27; ++ij) {
            dndraft_cfl_scaling(ij, i_type, i_layr) = one;
          } }
        } }
      } }
    }
    { const int _e28 = k_top_conv;
    for (k = k_bot_conv; k <= _e28; ++k) {
      if ((cmpr_any(k).n_points > 0)) {
        { const int _e29 = cmpr_any(k).n_points;
        for (ic = 1; ic <= _e29; ++ic) {
          i = cmpr_any(k).index_i(ic);
          j = cmpr_any(k).index_j(ic);
          index_ic_k(((nx_full * ((j - 1))) + i)) = ic;
        } }
        if (((n_updraft_types > 0) && (n_updraft_layers > 0))) {
          cfl_limit_scaling(n_updraft_types, n_updraft_layers, cmpr_any(k).n_points, ptr(cfl_scaling(k).f), &updraft_res_source(updraft_res_source.lb(1), updraft_res_source.lb(2), k), ij_first, ij_last, ptr(index_ic_k), ptr(updraft_cfl_scaling));
          if (l_updraft_fallback) {
            cfl_limit_scaling(n_updraft_types, n_updraft_layers, cmpr_any(k).n_points, ptr(cfl_scaling(k).f), &updraft_fallback_res_source(updraft_fallback_res_source.lb(1), updraft_fallback_res_source.lb(2), k), ij_first, ij_last, ptr(index_ic_k), ptr(updraft_cfl_scaling));
          }
        }
        if (((n_dndraft_types > 0) && (n_dndraft_layers > 0))) {
          cfl_limit_scaling(n_dndraft_types, n_dndraft_layers, cmpr_any(k).n_points, ptr(cfl_scaling(k).f), &dndraft_res_source(dndraft_res_source.lb(1), dndraft_res_source.lb(2), k), ij_first, ij_last, ptr(index_ic_k), ptr(dndraft_cfl_scaling));
          if (l_dndraft_fallback) {
            cfl_limit_scaling(n_dndraft_types, n_dndraft_layers, cmpr_any(k).n_points, ptr(cfl_scaling(k).f), &dndraft_fallback_res_source(dndraft_fallback_res_source.lb(1), dndraft_fallback_res_source.lb(2), k), ij_first, ij_last, ptr(index_ic_k), ptr(dndraft_cfl_scaling));
          }
        }
      }
    } }
    cfl_scaling = decltype(cfl_scaling)();
    if (((n_updraft_types > 0) && (n_updraft_layers > 0))) {
      { const int _e30 = n_updraft_layers;
      for (i_layr = 1; i_layr <= _e30; ++i_layr) {
        { const int _e31 = n_updraft_types;
        for (i_type = 1; i_type <= _e31; ++i_type) {
          { const int _e32 = ij_last;
          for (ij = ij_first; ij <= _e32; ++ij) {
            updraft_scaling(ij, i_type, i_layr) = (updraft_scaling(ij, i_type, i_layr) * updraft_cfl_scaling(ij, i_type, i_layr));
          } }
        } }
      } }
    }
    if (((n_dndraft_types > 0) && (n_dndraft_layers > 0))) {
      { const int _e33 = n_dndraft_layers;
      for (i_layr = 1; i_layr <= _e33; ++i_layr) {
        { const int _e34 = n_dndraft_types;
        for (i_type = 1; i_type <= _e34; ++i_type) {
          { const int _e35 = ij_last;
          for (ij = ij_first; ij <= _e35; ++ij) {
            dndraft_scaling(ij, i_type, i_layr) = (dndraft_scaling(ij, i_type, i_layr) * dndraft_cfl_scaling(ij, i_type, i_layr));
          } }
        } }
      } }
    }
  }
  { const int _e36 = k_top_conv;
  for (k = k_bot_conv; k <= _e36; ++k) {
    if ((cmpr_any(k).n_points > 0)) {
      if (((n_updraft_types > 0) && (n_updraft_layers > 0))) {
        apply_scaling(n_updraft_types, n_updraft_layers, n_fields_tot, cmpr_any(k).n_points, ij_first, ij_last, ptr(updraft_scaling), &updraft_res_source(updraft_res_source.lb(1), updraft_res_source.lb(2), k));
        if (l_updraft_fallback) {
          apply_scaling(n_updraft_types, n_updraft_layers, n_fields_tot, cmpr_any(k).n_points, ij_first, ij_last, ptr(updraft_scaling), &updraft_fallback_res_source(updraft_fallback_res_source.lb(1), updraft_fallback_res_source.lb(2), k));
        }
      }
      if (((n_dndraft_types > 0) && (n_dndraft_layers > 0))) {
        apply_scaling(n_dndraft_types, n_dndraft_layers, n_fields_tot, cmpr_any(k).n_points, ij_first, ij_last, ptr(dndraft_scaling), &dndraft_res_source(dndraft_res_source.lb(1), dndraft_res_source.lb(2), k));
        if (l_dndraft_fallback) {
          apply_scaling(n_dndraft_types, n_dndraft_layers, n_fields_tot, cmpr_any(k).n_points, ij_first, ij_last, ptr(dndraft_scaling), &dndraft_fallback_res_source(dndraft_fallback_res_source.lb(1), dndraft_fallback_res_source.lb(2), k));
        }
      }
    }
  } }
  if ((n_fields_2d > 0)) {
    if (((n_updraft_types > 0) && (n_updraft_layers > 0))) {
      fields_2d_scaling(ij_first, ij_last, n_updraft_types, n_updraft_layers, ptr(updraft_scaling), ptr(updraft_fields_2d));
    }
    if (((n_dndraft_types > 0) && (n_dndraft_layers > 0))) {
      fields_2d_scaling(ij_first, ij_last, n_dndraft_types, n_dndraft_layers, ptr(dndraft_scaling), ptr(dndraft_fields_2d));
    }
  }
  if (((n_updraft_types > 0) && (n_updraft_layers > 0))) {
    if ((comorph_diags.updraft.n_diags > 0)) {
      draft_diags_scaling(n_updraft_types, n_updraft_layers, ij_first, ij_last, ptr(updraft_scaling), comorph_diags.updraft, updraft_diags_super);
    }
    if (l_updraft_fallback) {
      if ((comorph_diags.updraft_fallback.n_diags > 0)) {
        draft_diags_scaling(n_updraft_types, n_updraft_layers, ij_first, ij_last, ptr(updraft_scaling), comorph_diags.updraft_fallback, updraft_fallback_diags_super);
      }
    }
  }
  if (((n_dndraft_types > 0) && (n_dndraft_layers > 0))) {
    if ((comorph_diags.dndraft.n_diags > 0)) {
      draft_diags_scaling(n_dndraft_types, n_dndraft_layers, ij_first, ij_last, ptr(dndraft_scaling), comorph_diags.dndraft, dndraft_diags_super);
    }
    if (l_dndraft_fallback) {
      if ((comorph_diags.dndraft_fallback.n_diags > 0)) {
        draft_diags_scaling(n_dndraft_types, n_dndraft_layers, ij_first, ij_last, ptr(dndraft_scaling), comorph_diags.dndraft_fallback, dndraft_fallback_diags_super);
      }
    }
  }
  return;
}

}  // namespace lfric::physics::cm
