// calc_diag_conv_cloud (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_diag_conv_cloud.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/cloudfracs_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/cmpr_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/init_zero.hpp"
#include "science/physics_schemes/comorph/gen/add_conv_cloud.hpp"
#include "science/physics_schemes/comorph/gen/compress.hpp"
#include "science/physics_schemes/comorph/gen/set_qsat.hpp"
#include "science/physics_schemes/comorph/gen/decompress.hpp"

namespace lfric::physics::cm {

// zero_diag_conv_cloud (calc_diag_conv_cloud.f90 lines 299-398)
void zero_diag_conv_cloud(int ij_0, int ij_1, int k, cmpr_type* cmpr_any_p, cloudfracs_type& cloudfracs) {
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::nx_full;
  using cloudfracs_type_mod::n_convcloud;
  V1<cmpr_type> cmpr_any{cmpr_any_p, k_bot_conv};
  [[maybe_unused]] A1<lg> l_mask(ij_0, ij_1);
  cmpr_type cmpr_none;
  [[maybe_unused]] A1<int> lb(1, 3);
  [[maybe_unused]] A1<int> ub(1, 3);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  cmpr_none.n_points = (((ij_1 - ij_0) + 1) - cmpr_any(k).n_points);
  cmpr_alloc(cmpr_none, cmpr_none.n_points);
  if ((cmpr_any(k).n_points > 0)) {
    { const int _e1 = ij_1;
    for (ij = ij_0; ij <= _e1; ++ij) {
      l_mask(ij) = true;
    } }
    { const int _e2 = cmpr_any(k).n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      i = cmpr_any(k).index_i(ic);
      j = cmpr_any(k).index_j(ic);
      ij = ((nx_full * ((j - 1))) + i);
      l_mask(ij) = false;
    } }
    cmpr_none.n_points = 0;
    { const int _e3 = ij_1;
    for (ij = ij_0; ij <= _e3; ++ij) {
      if (l_mask(ij)) {
        cmpr_none.n_points = (cmpr_none.n_points + 1);
        j = (1 + (((ij - 1)) / nx_full));
        i = (ij - (nx_full * ((j - 1))));
        cmpr_none.index_i(cmpr_none.n_points) = i;
        cmpr_none.index_j(cmpr_none.n_points) = j;
      }
    } }
  } else {
    { const int _e4 = ij_1;
    for (ij = ij_0; ij <= _e4; ++ij) {
      j = (1 + (((ij - 1)) / nx_full));
      i = (ij - (nx_full * ((j - 1))));
      ic = ((ij - ij_0) + 1);
      cmpr_none.index_i(ic) = i;
      cmpr_none.index_j(ic) = j;
    } }
  }
  { const int _e5 = n_convcloud;
  for (i_field = 1; i_field <= _e5; ++i_field) {
    for (int _i6 = 1; _i6 <= 3; ++_i6)
      lb(_i6) = cloudfracs.convcloud_list(i_field).pt.lb(_i6 - (1) + 1);
    for (int _i7 = 1; _i7 <= 3; ++_i7)
      ub(_i7) = cloudfracs.convcloud_list(i_field).pt.ub(_i7 - (1) + 1);
    init_zero_cmpr(cmpr_none, &lb(1), &ub(1), &cloudfracs.convcloud_list(i_field).pt(cloudfracs.convcloud_list(i_field).pt.lb(1), cloudfracs.convcloud_list(i_field).pt.lb(2), k));
  } }
  cmpr_dealloc(cmpr_none);
  return;
}

// calc_diag_conv_cloud (calc_diag_conv_cloud.f90 lines 34-289)
void calc_diag_conv_cloud(int n_updraft_layers, int n_dndraft_layers, int n_points_super, int n_fields_tot, cmpr_type* cmpr_any_p, int k, int ij_first, int ij_last, int* index_ic_p, V3<res_source_type> updraft_res_source_v, V3<res_source_type> updraft_fallback_res_source_v, V3<res_source_type> dndraft_res_source_v, V3<res_source_type> dndraft_fallback_res_source_v, int* lb_p_p, int* ub_p_p, double* pressure_p, float* fields_k_p, cloudfracs_type& cloudfracs) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::n_updraft_types;
  using comorph_constants_mod::n_dndraft_types;
  using comorph_constants_mod::l_updraft_fallback;
  using comorph_constants_mod::l_dndraft_fallback;
  using comorph_constants_mod::max_sigma;
  using comorph_constants_mod::max_water_frac;
  using comorph_constants_mod::melt_temp;
  using comorph_constants_mod::homnuc_temp;
  using comorph_constants_mod::i_convcloud;
  using comorph_constants_mod::i_convcloud_bulkonly;
  using comorph_constants_mod::i_convcloud_mph;
  using cloudfracs_type_mod::n_convcloud;
  using cloudfracs_type_mod::i_frac_liq_conv;
  using cloudfracs_type_mod::i_frac_bulk_conv;
  using cloudfracs_type_mod::i_q_cl_conv;
  using cloudfracs_type_mod::i_q_cf_conv;
  using cloudfracs_type_mod::i_q_c_conv;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_q_cl;
  using fields_type_mod::i_q_cf;
  V1<cmpr_type> cmpr_any{cmpr_any_p, k_bot_conv};
  V2<int> index_ic{index_ic_p, ij_first, (ij_last) - (ij_first) + 1, (k_bot_conv - 1), ((k_top_conv + 1)) - ((k_bot_conv - 1)) + 1};
  V3<res_source_type> updraft_res_source = rebase(updraft_res_source_v, 1, 1, 1);
  V3<res_source_type> updraft_fallback_res_source = rebase(updraft_fallback_res_source_v, 1, 1, 1);
  V3<res_source_type> dndraft_res_source = rebase(dndraft_res_source_v, 1, 1, 1);
  V3<res_source_type> dndraft_fallback_res_source = rebase(dndraft_fallback_res_source_v, 1, 1, 1);
  V1<int> lb_p{lb_p_p, 1};
  V1<int> ub_p{ub_p_p, 1};
  V3<double> pressure{pressure_p, lb_p(1), (ub_p(1)) - (lb_p(1)) + 1, lb_p(2), (ub_p(2)) - (lb_p(2)) + 1, lb_p(3), (ub_p(3)) - (lb_p(3)) + 1};
  V2<float> fields_k{fields_k_p, 1, (n_points_super), 1, (n_fields_tot)};
  [[maybe_unused]] A2<float> conv_cloud(1, cmpr_any(k).n_points, 1, n_convcloud);
  [[maybe_unused]] A1<float> pressure_k(1, cmpr_any(k).n_points);
  [[maybe_unused]] A1<float> qsat_liq(1, cmpr_any(k).n_points);
  [[maybe_unused]] float q_tot_mean = uninit_value<float>();
  [[maybe_unused]] float q_tot_conv = uninit_value<float>();
  [[maybe_unused]] float tmp = uninit_value<float>();
  [[maybe_unused]] A1<int> lb(1, 3);
  [[maybe_unused]] A1<int> ub(1, 3);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  { const int _e1 = n_convcloud;
  for (i_field = 1; i_field <= _e1; ++i_field) {
    { const int _e2 = cmpr_any(k).n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      conv_cloud(ic, i_field) = zero;
    } }
  } }
  if (((n_updraft_types > 0) && (n_updraft_layers > 0))) {
    add_conv_cloud(cmpr_any(k).n_points, n_updraft_types, n_updraft_layers, ij_first, ij_last, &index_ic(ij_first, k), &updraft_res_source(updraft_res_source.lb(1), updraft_res_source.lb(2), k), ptr(conv_cloud));
    if (l_updraft_fallback) {
      add_conv_cloud(cmpr_any(k).n_points, n_updraft_types, n_updraft_layers, ij_first, ij_last, &index_ic(ij_first, k), &updraft_fallback_res_source(updraft_fallback_res_source.lb(1), updraft_fallback_res_source.lb(2), k), ptr(conv_cloud));
    }
  }
  if (((n_dndraft_types > 0) && (n_dndraft_layers > 0))) {
    add_conv_cloud(cmpr_any(k).n_points, n_dndraft_types, n_dndraft_layers, ij_first, ij_last, &index_ic(ij_first, k), &dndraft_res_source(dndraft_res_source.lb(1), dndraft_res_source.lb(2), k), ptr(conv_cloud));
    if (l_dndraft_fallback) {
      add_conv_cloud(cmpr_any(k).n_points, n_dndraft_types, n_dndraft_layers, ij_first, ij_last, &index_ic(ij_first, k), &dndraft_fallback_res_source(dndraft_fallback_res_source.lb(1), dndraft_fallback_res_source.lb(2), k), ptr(conv_cloud));
    }
  }
  { const int _e3 = cmpr_any(k).n_points;
  for (ic = 1; ic <= _e3; ++ic) {
    if ((conv_cloud(ic, i_frac_bulk_conv) > max_sigma)) {
      tmp = (max_sigma / conv_cloud(ic, i_frac_bulk_conv));
      { const int _e4 = n_convcloud;
      for (i_field = 1; i_field <= _e4; ++i_field) {
        conv_cloud(ic, i_field) = (conv_cloud(ic, i_field) * tmp);
      } }
    }
  } }
  compress(cmpr_any(k), &lb_p(1), &ub_p(1), &pressure(lb_p(1), lb_p(2), k), ptr(pressure_k));
  set_qsat_liq(cmpr_any(k).n_points, &fields_k(1, i_temperature), ptr(pressure_k), ptr(qsat_liq));
  { const int _e5 = cmpr_any(k).n_points;
  for (ic = 1; ic <= _e5; ++ic) {
    q_tot_mean = fmax2(((fields_k(ic, i_q_vap) + fields_k(ic, i_q_cl)) + fields_k(ic, i_q_cf)), zero);
    if ((i_convcloud == i_convcloud_bulkonly)) {
      tmp = fmax2(fmin2((((fields_k(ic, i_temperature) - homnuc_temp)) / ((melt_temp - homnuc_temp))), one), zero);
      q_tot_conv = (conv_cloud(ic, i_q_c_conv) + (conv_cloud(ic, i_frac_bulk_conv) * (((tmp * qsat_liq(ic)) + (((one - tmp)) * fmax2(fields_k(ic, i_q_vap), zero))))));
    } else {
      q_tot_conv = ((conv_cloud(ic, i_q_cl_conv) + (conv_cloud(ic, i_frac_liq_conv) * qsat_liq(ic))) + (((conv_cloud(ic, i_frac_bulk_conv) - conv_cloud(ic, i_frac_liq_conv))) * fmax2(fields_k(ic, i_q_vap), zero)));
      if ((i_convcloud == i_convcloud_mph)) {
        q_tot_conv = (q_tot_conv + conv_cloud(ic, i_q_cf_conv));
      }
    }
    if ((q_tot_conv > (max_water_frac * q_tot_mean))) {
      tmp = (((max_water_frac * q_tot_mean)) / q_tot_conv);
      { const int _e6 = n_convcloud;
      for (i_field = 1; i_field <= _e6; ++i_field) {
        conv_cloud(ic, i_field) = (conv_cloud(ic, i_field) * tmp);
      } }
    }
  } }
  { const int _e7 = n_convcloud;
  for (i_field = 1; i_field <= _e7; ++i_field) {
    for (int _i8 = 1; _i8 <= 3; ++_i8)
      lb(_i8) = cloudfracs.convcloud_list(i_field).pt.lb(_i8 - (1) + 1);
    for (int _i9 = 1; _i9 <= 3; ++_i9)
      ub(_i9) = cloudfracs.convcloud_list(i_field).pt.ub(_i9 - (1) + 1);
    decompress(cmpr_any(k), &conv_cloud(1, i_field), &lb(1), &ub(1), &cloudfracs.convcloud_list(i_field).pt(cloudfracs.convcloud_list(i_field).pt.lb(1), cloudfracs.convcloud_list(i_field).pt.lb(2), k));
  } }
  return;
}

}  // namespace lfric::physics::cm
