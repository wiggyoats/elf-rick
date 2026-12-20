// conv_genesis_ctl (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/conv_genesis_ctl.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/grid_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/turb_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/cloudfracs_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/cmpr_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/parcel_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/compress.hpp"
#include "science/physics_schemes/comorph/gen/grid_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/force_cloudfrac_consistency.hpp"
#include "science/physics_schemes/comorph/gen/set_cloudfracs_k.hpp"
#include "science/physics_schemes/comorph/gen/set_l_within_bl.hpp"
#include "science/physics_schemes/comorph/gen/init_mass_moist_frac.hpp"
#include "science/physics_schemes/comorph/gen/par_gen_distinct_layers.hpp"

namespace lfric::physics::cm {

// conv_genesis_ctl (conv_genesis_ctl.f90 lines 33-552)
void conv_genesis_ctl(int max_points, int ij_first, int ij_last, int n_fields_tot, lg l_tracer, grid_type& grid, turb_type& turb, cloudfracs_type& cloudfracs, fields_type& fields, double* layer_mass_p, double* virt_temp_n_p, lg* l_init_poss_p, int& n_updraft_layers, A3<parcel_type>& updraft_par_gen, int& n_dndraft_layers, A3<parcel_type>& dndraft_par_gen, genesis_diags_type& genesis_diags) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::k_top_init;
  using comorph_constants_mod::n_updraft_types;
  using comorph_constants_mod::n_dndraft_types;
  using comorph_constants_mod::l_turb_par_gen;
  using comorph_constants_mod::l_cv_cloudfrac;
  using comorph_constants_mod::i_check_bad_values_cmpr;
  using comorph_constants_mod::i_check_bad_none;
  using grid_type_mod::n_grid;
  using turb_type_mod::n_turb;
  using cloudfracs_type_mod::n_cloudfracs;
  using fields_type_mod::field_positive;
  using fields_type_mod::i_cf_liq;
  V3<double> layer_mass{layer_mass_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<double> virt_temp_n{virt_temp_n_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<lg> l_init_poss{l_init_poss_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_init) - (k_bot_conv) + 1};
  [[maybe_unused]] A2<parcel_type> updraft_par_gen_tmp;
  [[maybe_unused]] A2<parcel_type> dndraft_par_gen_tmp;
  [[maybe_unused]] A1<float> layer_mass_k(1, max_points);
  [[maybe_unused]] A3<float> grid_full(1, max_points, 1, n_grid, (-1), 1);
  [[maybe_unused]] A3<float> grid_half(1, max_points, 1, n_grid, 0, 1);
  [[maybe_unused]] A2<float> virt_temp_cmpr(1, max_points, (-1), 1);
  [[maybe_unused]] A3<float> fields_cmpr(1, max_points, 1, n_fields_tot, (-1), 1);
  [[maybe_unused]] A2<float> cloudfracs_k(1, max_points, 1, n_cloudfracs);
  [[maybe_unused]] A3<float> turb_cmpr(1, max_points, 1, n_turb, 0, 1);
  [[maybe_unused]] A1<float> turb_len_k(1, max_points);
  [[maybe_unused]] A1<float> par_radius_amp_cmpr(1, max_points);
  [[maybe_unused]] A1<lg> l_within_bl(1, max_points);
  [[maybe_unused]] A2<float> diags_super(1, max_points, 1, genesis_diags.n_diags);
  [[maybe_unused]] lg l_down = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int kp1 = uninit_value<int>();
  [[maybe_unused]] int km1 = uninit_value<int>();
  [[maybe_unused]] int kph = uninit_value<int>();
  [[maybe_unused]] int kmh = uninit_value<int>();
  [[maybe_unused]] int k_c = uninit_value<int>();
  [[maybe_unused]] int kp1_c = uninit_value<int>();
  [[maybe_unused]] int km1_c = uninit_value<int>();
  [[maybe_unused]] int kph_c = uninit_value<int>();
  [[maybe_unused]] int kmh_c = uninit_value<int>();
  cmpr_type cmpr_init;
  [[maybe_unused]] A1<int> lb(1, 3);
  [[maybe_unused]] A1<int> ub(1, 3);
  [[maybe_unused]] A1<int> lb2(1, 2);
  [[maybe_unused]] A1<int> ub2(1, 2);
  std::string where_string;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int k2 = uninit_value<int>();
  [[maybe_unused]] int k2_c = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  [[maybe_unused]] int i_diag = uninit_value<int>();
  [[maybe_unused]] int i_super = uninit_value<int>();
  n_updraft_layers = 0;
  n_dndraft_layers = 0;
  updraft_par_gen_tmp = A2<parcel_type>(1, n_updraft_types, k_bot_conv, k_top_init);
  dndraft_par_gen_tmp = A2<parcel_type>(1, n_dndraft_types, k_bot_conv, k_top_init);
  { const int _e1 = k_top_init;
  for (k = k_bot_conv; k <= _e1; ++k) {
    { const int _e2 = n_updraft_types;
    for (i_type = 1; i_type <= _e2; ++i_type) {
      updraft_par_gen_tmp(i_type, k).cmpr.n_points = 0;
    } }
    { const int _e3 = n_dndraft_types;
    for (i_type = 1; i_type <= _e3; ++i_type) {
      dndraft_par_gen_tmp(i_type, k).cmpr.n_points = 0;
    } }
  } }
  cmpr_alloc(cmpr_init, max_points);
  { const int _e4 = k_top_init;
  for (k = k_bot_conv; k <= _e4; ++k) {
    kph = (k + 1);
    kmh = k;
    kp1 = (k + 1);
    km1 = (k - 1);
    if ((k == k_bot_conv)) {
      km1 = k;
    }
    if ((k == k_top_conv)) {
      kp1 = k;
    }
    km1_c = (km1 - k);
    kmh_c = (kmh - k);
    k_c = 0;
    kph_c = (kph - k);
    kp1_c = (kp1 - k);
    cmpr_init.n_points = 0;
    { const int _e5 = ij_last;
    for (ij = ij_first; ij <= _e5; ++ij) {
      j = (1 + (((ij - 1)) / nx_full));
      i = (ij - (nx_full * ((j - 1))));
      if (l_init_poss(i, j, k)) {
        cmpr_init.n_points = (cmpr_init.n_points + 1);
        cmpr_init.index_i(cmpr_init.n_points) = i;
        cmpr_init.index_j(cmpr_init.n_points) = j;
      }
    } }
    if ((cmpr_init.n_points > 0)) {
      if (((n_updraft_types > 0) && (k < k_top_conv))) {
        { const int _e6 = n_updraft_types;
        for (i_type = 1; i_type <= _e6; ++i_type) {
          parcel_alloc(l_tracer, cmpr_init.n_points, updraft_par_gen_tmp(i_type, k));
          cmpr_copy(cmpr_init, updraft_par_gen_tmp(i_type, k).cmpr);
          parcel_init_zero(l_tracer, updraft_par_gen_tmp(i_type, k));
        } }
      }
      if (((n_dndraft_types > 0) && (k > k_bot_conv))) {
        { const int _e7 = n_dndraft_types;
        for (i_type = 1; i_type <= _e7; ++i_type) {
          parcel_alloc(l_tracer, cmpr_init.n_points, dndraft_par_gen_tmp(i_type, k));
          cmpr_copy(cmpr_init, dndraft_par_gen_tmp(i_type, k).cmpr);
          parcel_init_zero(l_tracer, dndraft_par_gen_tmp(i_type, k));
        } }
      }
      lb2(1 + 0) = 1;
      lb2(1 + 1) = 1;
      ub2(1 + 0) = nx_full;
      ub2(1 + 1) = ny_full;
      compress(cmpr_init, ptr(lb2), ptr(ub2), &layer_mass(1, 1, k), ptr(layer_mass_k));
      { const int _e10 = kp1;
      for (k2 = km1; k2 <= _e10; ++k2) {
        k2_c = (k2 - k);
        grid_compress(grid, cmpr_init, &k2, cm_tmp(V2<float>{&grid_full(1, 1, k2_c), 1, (max_points) - (1) + 1, 1, (n_grid) - (1) + 1}), nullptr, nullptr);
      } }
      { const int _e11 = kph;
      for (k2 = kmh; k2 <= _e11; ++k2) {
        k2_c = (k2 - k);
        grid_compress(grid, cmpr_init, nullptr, nullptr, &k2, cm_tmp(V2<float>{&grid_half(1, 1, k2_c), 1, (max_points) - (1) + 1, 1, (n_grid) - (1) + 1}));
      } }
      { const int _e12 = n_fields_tot;
      for (i_field = 1; i_field <= _e12; ++i_field) {
        for (int _i13 = 1; _i13 <= 3; ++_i13)
          lb(_i13) = fields.list(i_field).pt.lb(_i13 - (1) + 1);
        for (int _i14 = 1; _i14 <= 3; ++_i14)
          ub(_i14) = fields.list(i_field).pt.ub(_i14 - (1) + 1);
        { const int _e15 = kp1;
        for (k2 = km1; k2 <= _e15; ++k2) {
          k2_c = (k2 - k);
          compress(cmpr_init, &lb(1), &ub(1), &fields.list(i_field).pt(fields.list(i_field).pt.lb(1), fields.list(i_field).pt.lb(2), k2), &fields_cmpr(1, i_field, k2_c));
        } }
        if (field_positive(i_field)) {
          { const int _e16 = kp1;
          for (k2 = km1; k2 <= _e16; ++k2) {
            k2_c = (k2 - k);
            { const int _e17 = cmpr_init.n_points;
            for (ic = 1; ic <= _e17; ++ic) {
              fields_cmpr(ic, i_field, k2_c) = fmax2(fields_cmpr(ic, i_field, k2_c), zero);
            } }
          } }
        }
      } }
      if (l_cv_cloudfrac) {
        { const int _e18 = kp1;
        for (k2 = km1; k2 <= _e18; ++k2) {
          k2_c = (k2 - k);
          force_cloudfrac_consistency(cmpr_init.n_points, max_points, &fields_cmpr(1, i_cf_liq, k2_c));
        } }
      }
      set_cloudfracs_k(max_points, n_fields_tot, k, cmpr_init, &fields_cmpr(1, 1, k_c), cloudfracs, ptr(cloudfracs_k));
      for (int _i19 = 1; _i19 <= 3; ++_i19)
        lb(_i19) = grid.height_half.lb(_i19 - (1) + 1);
      for (int _i20 = 1; _i20 <= 3; ++_i20)
        ub(_i20) = grid.height_half.ub(_i20 - (1) + 1);
      for (int _i21 = 1; _i21 <= 2; ++_i21)
        lb2(_i21) = turb.z_bl_top.lb(_i21 - (1) + 1);
      for (int _i22 = 1; _i22 <= 2; ++_i22)
        ub2(_i22) = turb.z_bl_top.ub(_i22 - (1) + 1);
      set_l_within_bl(cmpr_init, k, ptr(lb), ptr(ub), ptr(grid.height_half), ptr(lb2), ptr(ub2), ptr(turb.z_bl_top), ptr(l_within_bl));
      if (l_turb_par_gen) {
        { const int _e23 = n_turb;
        for (i_field = 1; i_field <= _e23; ++i_field) {
          for (int _i24 = 1; _i24 <= 3; ++_i24)
            lb(_i24) = turb.list(i_field).pt.lb(_i24 - (1) + 1);
          for (int _i25 = 1; _i25 <= 3; ++_i25)
            ub(_i25) = turb.list(i_field).pt.ub(_i25 - (1) + 1);
          { const int _e26 = kph;
          for (k2 = kmh; k2 <= _e26; ++k2) {
            k2_c = (k2 - k);
            compress(cmpr_init, &lb(1), &ub(1), &turb.list(i_field).pt(turb.list(i_field).pt.lb(1), turb.list(i_field).pt.lb(2), k2), &turb_cmpr(1, i_field, k2_c));
          } }
        } }
      }
      for (int _i27 = 1; _i27 <= 3; ++_i27)
        lb(_i27) = turb.lengthscale.lb(_i27 - (1) + 1);
      for (int _i28 = 1; _i28 <= 3; ++_i28)
        ub(_i28) = turb.lengthscale.ub(_i28 - (1) + 1);
      compress(cmpr_init, &lb(1), &ub(1), &turb.lengthscale(turb.lengthscale.lb(1), turb.lengthscale.lb(2), k), ptr(turb_len_k));
      for (int _i29 = 1; _i29 <= 2; ++_i29)
        lb2(_i29) = turb.par_radius_amp.lb(_i29 - (1) + 1);
      for (int _i30 = 1; _i30 <= 2; ++_i30)
        ub2(_i30) = turb.par_radius_amp.ub(_i30 - (1) + 1);
      compress(cmpr_init, ptr(lb2), ptr(ub2), &turb.par_radius_amp(turb.par_radius_amp.lb(1), turb.par_radius_amp.lb(2)), ptr(par_radius_amp_cmpr));
      lb2(1 + 0) = 1;
      lb2(1 + 1) = 1;
      ub2(1 + 0) = nx_full;
      ub2(1 + 1) = ny_full;
      { const int _e33 = kp1;
      for (k2 = km1; k2 <= _e33; ++k2) {
        k2_c = (k2 - k);
        compress(cmpr_init, ptr(lb2), ptr(ub2), &virt_temp_n(1, 1, k2), &virt_temp_cmpr(1, k2_c));
      } }
      if ((genesis_diags.n_diags > 0)) {
        throw std::runtime_error("conv_genesis_ctl: lines 431-435 not ported (not run in the BOMEX reference)");
      }
      init_mass_moist_frac(cmpr_init.n_points, max_points, l_tracer, n_fields_tot, cmpr_init, k, ptr(l_within_bl), ptr(layer_mass_k), ptr(turb_len_k), ptr(par_radius_amp_cmpr), &turb_cmpr(1, 1, kmh_c), &turb_cmpr(1, 1, kph_c), &grid_full(1, 1, km1_c), &grid_half(1, 1, kmh_c), &grid_full(1, 1, k_c), &grid_half(1, 1, kph_c), &grid_full(1, 1, kp1_c), &fields_cmpr(1, 1, km1_c), &fields_cmpr(1, 1, k_c), &fields_cmpr(1, 1, kp1_c), ptr(cloudfracs_k), &virt_temp_cmpr(1, km1_c), &virt_temp_cmpr(1, k_c), &virt_temp_cmpr(1, kp1_c), &updraft_par_gen_tmp(updraft_par_gen_tmp.lb(1), k), &dndraft_par_gen_tmp(dndraft_par_gen_tmp.lb(1), k), genesis_diags, ptr(diags_super));
      { const int _e34 = n_updraft_types;
      for (i_type = 1; i_type <= _e34; ++i_type) {
        parcel_compress(l_tracer, updraft_par_gen_tmp(i_type, k));
      } }
      { const int _e35 = n_dndraft_types;
      for (i_type = 1; i_type <= _e35; ++i_type) {
        parcel_compress(l_tracer, dndraft_par_gen_tmp(i_type, k));
      } }
      if ((genesis_diags.n_diags > 0)) {
        throw std::runtime_error("conv_genesis_ctl: lines 466-472 not ported (not run in the BOMEX reference)");
      }
    }
  } }
  if ((n_updraft_types > 0)) {
    l_down = false;
    par_gen_distinct_layers(l_down, l_tracer, ij_first, ij_last, n_updraft_types, n_updraft_layers, ptr(updraft_par_gen_tmp), updraft_par_gen);
  }
  updraft_par_gen_tmp = decltype(updraft_par_gen_tmp)();
  if ((n_dndraft_types > 0)) {
    l_down = true;
    par_gen_distinct_layers(l_down, l_tracer, ij_first, ij_last, n_dndraft_types, n_dndraft_layers, ptr(dndraft_par_gen_tmp), dndraft_par_gen);
  }
  dndraft_par_gen_tmp = decltype(dndraft_par_gen_tmp)();
  if ((n_updraft_layers == 0)) updraft_par_gen = A3<parcel_type>(1, 1, 1, 1, 1, 1);
  if ((n_dndraft_layers == 0)) dndraft_par_gen = A3<parcel_type>(1, 1, 1, 1, 1, 1);
  if ((i_check_bad_values_cmpr > i_check_bad_none)) {
    if ((n_updraft_layers > 0)) {
      where_string = (std::string("End of conv_genesis_ctl call; ") + std::string("updraft_par_gen"));
      { const int _e36 = k_top_conv;
      for (k = k_bot_conv; k <= _e36; ++k) {
        { const int _e37 = n_updraft_layers;
        for (i_layr = 1; i_layr <= _e37; ++i_layr) {
          { const int _e38 = n_updraft_types;
          for (i_type = 1; i_type <= _e38; ++i_type) {
            if ((updraft_par_gen(i_type, i_layr, k).cmpr.n_points > 0)) {
              parcel_check_bad_values(updraft_par_gen(i_type, i_layr, k), n_fields_tot, k, std::string(where_string));
            }
          } }
        } }
      } }
    }
    if ((n_dndraft_layers > 0)) {
      where_string = (std::string("End of conv_genesis_ctl call; ") + std::string("dndraft_par_gen"));
      { const int _e39 = k_top_conv;
      for (k = k_bot_conv; k <= _e39; ++k) {
        { const int _e40 = n_dndraft_layers;
        for (i_layr = 1; i_layr <= _e40; ++i_layr) {
          { const int _e41 = n_dndraft_types;
          for (i_type = 1; i_type <= _e41; ++i_type) {
            if ((dndraft_par_gen(i_type, i_layr, k).cmpr.n_points > 0)) {
              parcel_check_bad_values(dndraft_par_gen(i_type, i_layr, k), n_fields_tot, k, std::string(where_string));
            }
          } }
        } }
      } }
    }
  }
  return;
}

}  // namespace lfric::physics::cm
