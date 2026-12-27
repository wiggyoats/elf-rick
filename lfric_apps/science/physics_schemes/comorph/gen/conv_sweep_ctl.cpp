// conv_sweep_ctl (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/conv_sweep_ctl.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/grid_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/env_half_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_2d_mod.hpp"
#include "science/physics_schemes/comorph/gen/parcel_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/res_source_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/cmpr_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/diags_super_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/calc_sum_massflux.hpp"
#include "science/physics_schemes/comorph/gen/calc_delta_tv.hpp"
#include "science/physics_schemes/comorph/gen/conv_sweep_compress.hpp"
#include "science/physics_schemes/comorph/gen/conv_level_step.hpp"
#include "science/physics_schemes/comorph/gen/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/entdet_res_source.hpp"
#include "science/physics_schemes/comorph/gen/save_parcel_bl_top.hpp"
#include "science/physics_schemes/comorph/gen/grid_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/parcel_diags_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/homog_conv_bl_ctl.hpp"

namespace lfric::physics::cm {

// conv_sweep_ctl (conv_sweep_ctl.f90 lines 55-1213)
void conv_sweep_ctl(int n_fields_tot, int n_conv_types, int n_conv_layers, int max_points, int ij_first, int ij_last, lg l_tracer, lg l_down, lg l_fallback, lg l_output_fallback, grid_type& grid, double* layer_mass_p, turb_type& turb, fields_type& fields, double* virt_temp_p, double* virt_temp_half_p, parcel_type* par_gen_p, A3<res_source_type>& res_source, A4<float>& fields_2d, draft_diags_type& draft_diags, draft_diags_super_type& draft_diags_super, A3<parcel_type>& fallback_par_gen) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::zero;
  using comorph_constants_mod::max_ent_frac_up;
  using comorph_constants_mod::max_ent_frac_up_fb;
  using comorph_constants_mod::max_ent_frac_dn;
  using comorph_constants_mod::max_ent_frac_dn_fb;
  using comorph_constants_mod::i_check_bad_values_cmpr;
  using comorph_constants_mod::i_check_bad_none;
  using comorph_constants_mod::l_homog_conv_bl;
  using grid_type_mod::n_grid;
  using grid_type_mod::i_pressure;
  using env_half_mod::n_env_half;
  using parcel_type_mod::i_massflux_d;
  using fields_2d_mod::n_fields_2d;
  V3<double> layer_mass{layer_mass_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<double> virt_temp{virt_temp_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<double> virt_temp_half{virt_temp_half_p, 1, (nx_full), 1, (ny_full), k_bot_conv, ((k_top_conv + 1)) - (k_bot_conv) + 1};
  V3<parcel_type> par_gen{par_gen_p, 1, (n_conv_types), 1, (n_conv_layers), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  [[maybe_unused]] A2<parcel_type> par_conv;
  [[maybe_unused]] A1<float> sum_massflux(ij_first, ij_last);
  [[maybe_unused]] A1<float> sum_massinit(ij_first, ij_last);
  [[maybe_unused]] A1<float> sum_massflux_cmpr(1, max_points);
  [[maybe_unused]] A1<float> delta_tv(ij_first, ij_last);
  [[maybe_unused]] A1<float> delta_tv_cmpr(1, max_points);
  [[maybe_unused]] lg l_any_conv = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_any_source = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int k_first = uninit_value<int>();
  [[maybe_unused]] int k_last = uninit_value<int>();
  [[maybe_unused]] int dk = uninit_value<int>();
  [[maybe_unused]] int k_next = uninit_value<int>();
  [[maybe_unused]] lg l_last_level = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_to_full_level = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] A2<float> grid_k_super(1, max_points, 1, n_grid);
  [[maybe_unused]] A2<float> grid_prev_super(1, max_points, 1, n_grid);
  [[maybe_unused]] A2<float> grid_next_super(1, max_points, 1, n_grid);
  [[maybe_unused]] A2<float> env_k_fields(1, max_points, 1, n_fields_tot);
  [[maybe_unused]] A1<float> layer_mass_step(1, max_points);
  [[maybe_unused]] A1<float> frac_level_step(1, max_points);
  [[maybe_unused]] A2<float> env_k_super(1, max_points, 1, n_env_half);
  [[maybe_unused]] A2<float> env_prev_super(1, max_points, 1, n_env_half);
  [[maybe_unused]] A2<float> env_next_super(1, max_points, 1, n_env_half);
  [[maybe_unused]] A1<lg> l_within_bl(1, max_points);
  [[maybe_unused]] float max_ent_frac = uninit_value<float>();
  diags_super_type plume_model_diags_step;
  res_source_type res_source_gen;
  [[maybe_unused]] A3<parcel_type> par_bl_top;
  [[maybe_unused]] A2<cmpr_type> cmpr_combined(1, n_conv_types, 1, n_conv_layers);
  [[maybe_unused]] A3<int> index_ic_conv(1, max_points, 1, n_conv_types, 1, n_conv_layers);
  [[maybe_unused]] A3<int> index_ic_gen(1, max_points, 1, n_conv_types, 1, n_conv_layers);
  [[maybe_unused]] A1<int> index_ij(1, max_points);
  cmpr_type cmpr_any;
  cmpr_type cmpr_tmp;
  [[maybe_unused]] lg l_reverse = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_ent = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  std::string draft_string;
  std::string where_string;
  [[maybe_unused]] A1<int> dgdims(1, 2);
  [[maybe_unused]] int n_points_gen = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  if (l_down) {
    if (l_fallback) {
      draft_string = "updraft fall-back";
    } else {
      draft_string = "primary downdraft";
    }
  } else {
    if (l_fallback) {
      draft_string = "downdraft fall-back";
    } else {
      draft_string = "primary updraft";
    }
  }
  res_source = A3<res_source_type>(1, n_conv_types, 1, n_conv_layers, k_bot_conv, k_top_conv);
  { const int _e1 = k_top_conv;
  for (k = k_bot_conv; k <= _e1; ++k) {
    { const int _e2 = n_conv_layers;
    for (i_layr = 1; i_layr <= _e2; ++i_layr) {
      { const int _e3 = n_conv_types;
      for (i_type = 1; i_type <= _e3; ++i_type) {
        res_source(i_type, i_layr, k).cmpr.n_points = 0;
      } }
    } }
  } }
  if ((!l_fallback)) {
    if ((n_fields_2d > 0)) {
      fields_2d = A4<float>(ij_first, ij_last, 1, n_fields_2d, 1, n_conv_types, 1, n_conv_layers);
      { const int _e4 = n_conv_layers;
      for (i_layr = 1; i_layr <= _e4; ++i_layr) {
        { const int _e5 = n_conv_types;
        for (i_type = 1; i_type <= _e5; ++i_type) {
          { const int _e6 = n_fields_2d;
          for (i_field = 1; i_field <= _e6; ++i_field) {
            { const int _e7 = ij_last;
            for (ij = ij_first; ij <= _e7; ++ij) {
              fields_2d(ij, i_field, i_type, i_layr) = zero;
            } }
          } }
        } }
      } }
    } else {
      throw std::runtime_error("conv_sweep_ctl: lines 412-412 not ported (not run in the BOMEX reference)");
    }
  }
  if ((!l_fallback)) {
    fallback_par_gen = A3<parcel_type>(1, n_conv_types, 1, n_conv_layers, k_bot_conv, k_top_conv);
    if (l_output_fallback) {
      throw std::runtime_error("conv_sweep_ctl: lines 426-432 not ported (not run in the BOMEX reference)");
    }
  }
  draft_diags_super.par = A3<diags_super_type>(1, n_conv_types, 1, n_conv_layers, k_bot_conv, k_top_conv);
  draft_diags_super.gen = A3<diags_super_type>(1, n_conv_types, 1, n_conv_layers, k_bot_conv, k_top_conv);
  draft_diags_super.plume_model = A3<diags_super_type>(1, n_conv_types, 1, n_conv_layers, k_bot_conv, k_top_conv);
  { const int _e8 = k_top_conv;
  for (k = k_bot_conv; k <= _e8; ++k) {
    { const int _e9 = n_conv_layers;
    for (i_layr = 1; i_layr <= _e9; ++i_layr) {
      { const int _e10 = n_conv_types;
      for (i_type = 1; i_type <= _e10; ++i_type) {
        draft_diags_super.par(i_type, i_layr, k).cmpr.n_points = 0;
        draft_diags_super.gen(i_type, i_layr, k).cmpr.n_points = 0;
        draft_diags_super.plume_model(i_type, i_layr, k).cmpr.n_points = 0;
      } }
    } }
  } }
  par_conv = A2<parcel_type>(1, n_conv_types, 1, n_conv_layers);
  { const int _e11 = n_conv_layers;
  for (i_layr = 1; i_layr <= _e11; ++i_layr) {
    { const int _e12 = n_conv_types;
    for (i_type = 1; i_type <= _e12; ++i_type) {
      parcel_alloc(l_tracer, max_points, par_conv(i_type, i_layr));
      par_conv(i_type, i_layr).cmpr.n_points = 0;
    } }
  } }
  res_source_alloc(l_tracer, max_points, res_source_gen);
  res_source_gen.cmpr.n_points = 0;
  { const int _e13 = n_conv_layers;
  for (i_layr = 1; i_layr <= _e13; ++i_layr) {
    { const int _e14 = n_conv_types;
    for (i_type = 1; i_type <= _e14; ++i_type) {
      cmpr_alloc(cmpr_combined(i_type, i_layr), max_points);
    } }
  } }
  cmpr_alloc(cmpr_any, max_points);
  cmpr_alloc(cmpr_tmp, max_points);
  if (l_homog_conv_bl) {
    par_bl_top = A3<parcel_type>(1, n_conv_types, 1, n_conv_layers, k_bot_conv, k_top_conv);
    { const int _e15 = k_top_conv;
    for (k = k_bot_conv; k <= _e15; ++k) {
      { const int _e16 = n_conv_layers;
      for (i_layr = 1; i_layr <= _e16; ++i_layr) {
        { const int _e17 = n_conv_types;
        for (i_type = 1; i_type <= _e17; ++i_type) {
          par_bl_top(i_type, i_layr, k).cmpr.n_points = 0;
        } }
      } }
    } }
  }
  if ((draft_diags.plume_model.n_diags > 0)) {
    diags_super_alloc(max_points, draft_diags.plume_model.n_diags_super, plume_model_diags_step);
  } else {
    plume_model_diags_step.super = A2<float>(1, 1, 1, 1);
  }
  if (l_down) {
    if (l_fallback) {
      max_ent_frac = max_ent_frac_dn_fb;
    } else {
      max_ent_frac = max_ent_frac_dn;
    }
  } else {
    if (l_fallback) {
      max_ent_frac = max_ent_frac_up_fb;
    } else {
      max_ent_frac = max_ent_frac_up;
    }
  }
  if (l_down) {
    k_first = k_top_conv;
    k_last = k_bot_conv;
    dk = (-1);
  } else {
    k_first = k_bot_conv;
    k_last = k_top_conv;
    dk = 1;
  }
  { const int _e18 = k_last; const int _s19 = dk;
  for (k = k_first; _s19 > 0 ? k <= _e18 : k >= _e18; k += _s19) {
    l_any_conv = false;
    l_any_source = false;
    { const int _e20 = n_conv_layers;
    for (i_layr = 1; i_layr <= _e20; ++i_layr) {
      { const int _e21 = n_conv_types;
      for (i_type = 1; i_type <= _e21; ++i_type) {
        if ((par_conv(i_type, i_layr).cmpr.n_points > 0)) l_any_conv = true;
        if ((par_gen(i_type, i_layr, k).cmpr.n_points > 0)) l_any_source = true;
      } }
    } }
    if ((l_any_conv || l_any_source)) {
      l_last_level = ((k == k_last));
      if (l_down) {
        k_next = k;
      } else {
        k_next = (k + 1);
      }
      calc_sum_massflux(n_conv_types, n_conv_layers, ij_first, ij_last, ptr(par_conv), ptr(sum_massflux));
      calc_sum_massflux(n_conv_types, n_conv_layers, ij_first, ij_last, &par_gen(1, 1, k), ptr(sum_massinit));
      cmpr_any.n_points = 0;
      { const int _e22 = ij_last;
      for (ij = ij_first; ij <= _e22; ++ij) {
        if (((sum_massflux(ij) > zero) || (sum_massinit(ij) > zero))) {
          cmpr_any.n_points = (cmpr_any.n_points + 1);
          cmpr_any.index_j(cmpr_any.n_points) = (1 + (((ij - 1)) / nx_full));
          cmpr_any.index_i(cmpr_any.n_points) = (ij - (nx_full * ((cmpr_any.index_j(cmpr_any.n_points) - 1))));
        }
      } }
      { const int _e23 = cmpr_any.n_points;
      for (ic = 1; ic <= _e23; ++ic) {
        ij = (cmpr_any.index_i(ic) + (nx_full * ((cmpr_any.index_j(ic) - 1))));
        delta_tv(ij) = zero;
      } }
      if ((!l_last_level)) {
        cmpr_tmp.n_points = 0;
        { const int _e24 = cmpr_any.n_points;
        for (ic = 1; ic <= _e24; ++ic) {
          ij = (cmpr_any.index_i(ic) + (nx_full * ((cmpr_any.index_j(ic) - 1))));
          if ((sum_massflux(ij) > zero)) {
            cmpr_tmp.n_points = (cmpr_tmp.n_points + 1);
            cmpr_tmp.index_i(cmpr_tmp.n_points) = cmpr_any.index_i(ic);
            cmpr_tmp.index_j(cmpr_tmp.n_points) = cmpr_any.index_j(ic);
          }
        } }
        if ((cmpr_tmp.n_points > 0)) {
          calc_delta_tv(false, cmpr_tmp, k, k_next, dk, ij_first, ij_last, ptr(virt_temp), ptr(layer_mass), grid, fields, ptr(delta_tv));
        }
      }
      { const int _e25 = n_conv_layers;
      for (i_layr = 1; i_layr <= _e25; ++i_layr) {
        { const int _e26 = n_conv_types;
        for (i_type = 1; i_type <= _e26; ++i_type) {
          cmpr_merge(par_conv(i_type, i_layr).cmpr, par_gen(i_type, i_layr, k).cmpr, cmpr_combined(i_type, i_layr), &index_ic_conv(1, i_type, i_layr), &index_ic_gen(1, i_type, i_layr));
          if ((cmpr_combined(i_type, i_layr).n_points > 0)) {
            res_source_alloc(l_tracer, cmpr_combined(i_type, i_layr).n_points, res_source(i_type, i_layr, k));
            res_source(i_type, i_layr, k).cmpr.n_points = cmpr_combined(i_type, i_layr).n_points;
            res_source_init_zero(l_tracer, res_source(i_type, i_layr, k));
            if ((draft_diags.plume_model.n_diags > 0)) {
              diags_super_alloc(cmpr_combined(i_type, i_layr).n_points, draft_diags.plume_model.n_diags_super, draft_diags_super.plume_model(i_type, i_layr, k));
              draft_diags_super.plume_model(i_type, i_layr, k).cmpr.n_points = cmpr_combined(i_type, i_layr).n_points;
              diags_super_init_zero(draft_diags.plume_model.n_diags_super, draft_diags_super.plume_model(i_type, i_layr, k));
            } else {
              draft_diags_super.plume_model(i_type, i_layr, k).super = A2<float>(1, 1, 1, 1);
            }
          }
        } }
      } }
      l_to_full_level = true;
      { const int _e27 = n_conv_layers;
      for (i_layr = 1; i_layr <= _e27; ++i_layr) {
        { const int _e28 = n_conv_types;
        for (i_type = 1; i_type <= _e28; ++i_type) {
          if ((par_conv(i_type, i_layr).cmpr.n_points > 0)) {
            cmpr_copy(par_conv(i_type, i_layr).cmpr, res_source(i_type, i_layr, k).cmpr);
            if ((draft_diags.plume_model.n_diags > 0)) {
              cmpr_copy(par_conv(i_type, i_layr).cmpr, draft_diags_super.plume_model(i_type, i_layr, k).cmpr);
            }
            for (int _i29 = 1; _i29 <= 2; ++_i29)
              dgdims(_i29) = draft_diags_super.plume_model(i_type, i_layr, k).super.ub(_i29 - (1) + 1);
            conv_sweep_compress(k, k_next, dk, max_points, ij_first, ij_last, n_fields_tot, l_to_full_level, par_conv(i_type, i_layr).cmpr, grid, turb, fields, ptr(virt_temp), ptr(virt_temp_half), ptr(layer_mass), ptr(sum_massflux), ptr(delta_tv), ptr(l_within_bl), ptr(grid_k_super), ptr(grid_prev_super), ptr(env_k_fields), ptr(env_k_super), ptr(env_prev_super), ptr(layer_mass_step), ptr(frac_level_step), ptr(delta_tv_cmpr), ptr(sum_massflux_cmpr), ptr(index_ij));
            if ((i_check_bad_values_cmpr > i_check_bad_none)) {
              where_string = (std::string((std::string("On input to 1st conv_level_step call for ") + std::string(ftrim(std::string(fadjustl(std::string(draft_string))))))) + std::string("; par_conv"));
              parcel_check_bad_values(par_conv(i_type, i_layr), n_fields_tot, k, std::string(where_string));
              where_string = (std::string((std::string("On input to 1st conv_level_step call for ") + std::string(ftrim(std::string(fadjustl(std::string(draft_string))))))) + std::string("; res_source"));
              res_source_check_bad_values(res_source(i_type, i_layr, k), n_fields_tot, k, std::string(where_string));
            }
            conv_level_step(par_conv(i_type, i_layr).cmpr.n_points, max_points, cmpr_combined(i_type, i_layr).n_points, dgdims(1), dgdims(2), n_fields_tot, l_down, l_tracer, l_last_level, l_to_full_level, ptr(l_within_bl), ptr(sum_massflux_cmpr), max_ent_frac, ptr(index_ij), ij_first, ij_last, par_conv(i_type, i_layr).cmpr, k, std::string(draft_string), ptr(grid_prev_super), ptr(grid_k_super), ptr(env_prev_super), ptr(env_k_super), ptr(env_k_fields), ptr(layer_mass_step), ptr(frac_level_step), ptr(delta_tv_cmpr), ptr(par_conv(i_type, i_layr).par_super), ptr(par_conv(i_type, i_layr).mean_super), ptr(par_conv(i_type, i_layr).core_super), ptr(res_source(i_type, i_layr, k).res_super), ptr(res_source(i_type, i_layr, k).fields_super), ptr(res_source(i_type, i_layr, k).convcloud_super), &fields_2d(fields_2d.lb(1), fields_2d.lb(2), i_type, i_layr), draft_diags.plume_model, ptr(draft_diags_super.plume_model(i_type, i_layr, k).super));
            if ((i_check_bad_values_cmpr > i_check_bad_none)) {
              where_string = (std::string((std::string("On output from 1st conv_level_step call for ") + std::string(ftrim(std::string(fadjustl(std::string(draft_string))))))) + std::string("; par_conv"));
              parcel_check_bad_values(par_conv(i_type, i_layr), n_fields_tot, k, std::string(where_string));
              where_string = (std::string((std::string("On output from 1st conv_level_step call for ") + std::string(ftrim(std::string(fadjustl(std::string(draft_string))))))) + std::string("; res_source"));
              res_source_check_bad_values(res_source(i_type, i_layr, k), n_fields_tot, k, std::string(where_string));
            }
          }
        } }
      } }
      { const int _e30 = n_conv_layers;
      for (i_layr = 1; i_layr <= _e30; ++i_layr) {
        { const int _e31 = n_conv_types;
        for (i_type = 1; i_type <= _e31; ++i_type) {
          if ((par_conv(i_type, i_layr).cmpr.n_points > 0)) {
            l_reverse = false;
            fields_k_conserved_vars(par_conv(i_type, i_layr).cmpr.n_points, max_points, n_fields_tot, l_reverse, ptr(par_conv(i_type, i_layr).mean_super));
          }
          if ((par_gen(i_type, i_layr, k).cmpr.n_points > 0)) {
            n_points_gen = par_gen(i_type, i_layr, k).mean_super.ub(1);
            l_reverse = false;
            fields_k_conserved_vars(par_gen(i_type, i_layr, k).cmpr.n_points, n_points_gen, n_fields_tot, l_reverse, ptr(par_gen(i_type, i_layr, k).mean_super));
            if ((par_conv(i_type, i_layr).cmpr.n_points > 0)) {
              res_source_gen.cmpr.n_points = par_gen(i_type, i_layr, k).cmpr.n_points;
              res_source_init_zero(l_tracer, res_source_gen);
              l_ent = true;
              entdet_res_source(par_gen(i_type, i_layr, k).cmpr.n_points, n_points_gen, max_points, n_fields_tot, l_ent, &par_gen(i_type, i_layr, k).par_super(par_gen(i_type, i_layr, k).par_super.lb(1), i_massflux_d), ptr(par_gen(i_type, i_layr, k).mean_super), ptr(res_source_gen.res_super), ptr(res_source_gen.fields_super));
              if ((cmpr_combined(i_type, i_layr).n_points > par_conv(i_type, i_layr).cmpr.n_points)) {
                parcel_expand(l_tracer, cmpr_combined(i_type, i_layr).n_points, &index_ic_conv(1, i_type, i_layr), par_conv(i_type, i_layr));
                cmpr_copy(cmpr_combined(i_type, i_layr), par_conv(i_type, i_layr).cmpr);
                res_source_expand(l_tracer, cmpr_combined(i_type, i_layr).n_points, &index_ic_conv(1, i_type, i_layr), res_source(i_type, i_layr, k));
                if ((draft_diags.plume_model.n_diags > 0)) {
                  throw std::runtime_error("conv_sweep_ctl: lines 865-869 not ported (not run in the BOMEX reference)");
                }
              }
              parcel_combine(l_tracer, l_down, &index_ic_gen(1, i_type, i_layr), par_gen(i_type, i_layr, k), par_conv(i_type, i_layr));
              res_source_combine(l_tracer, &index_ic_gen(1, i_type, i_layr), res_source_gen, res_source(i_type, i_layr, k));
            } else {
              l_ent = true;
              entdet_res_source(par_gen(i_type, i_layr, k).cmpr.n_points, n_points_gen, par_gen(i_type, i_layr, k).cmpr.n_points, n_fields_tot, l_ent, &par_gen(i_type, i_layr, k).par_super(par_gen(i_type, i_layr, k).par_super.lb(1), i_massflux_d), ptr(par_gen(i_type, i_layr, k).mean_super), ptr(res_source(i_type, i_layr, k).res_super), ptr(res_source(i_type, i_layr, k).fields_super));
              parcel_copy(l_tracer, par_gen(i_type, i_layr, k), par_conv(i_type, i_layr), nullptr);
            }
            cmpr_copy(cmpr_combined(i_type, i_layr), res_source(i_type, i_layr, k).cmpr);
            if ((draft_diags.plume_model.n_diags > 0)) {
              cmpr_copy(cmpr_combined(i_type, i_layr), draft_diags_super.plume_model(i_type, i_layr, k).cmpr);
            }
            if ((draft_diags.gen.n_diags > 0)) {
              throw std::runtime_error("conv_sweep_ctl: lines 918-930 not ported (not run in the BOMEX reference)");
            }
          }
          if ((par_conv(i_type, i_layr).cmpr.n_points > 0)) {
            l_reverse = true;
            fields_k_conserved_vars(par_conv(i_type, i_layr).cmpr.n_points, max_points, n_fields_tot, l_reverse, ptr(par_conv(i_type, i_layr).mean_super));
          }
        } }
      } }
      l_to_full_level = false;
      calc_sum_massflux(n_conv_types, n_conv_layers, ij_first, ij_last, ptr(par_conv), ptr(sum_massflux));
      if ((!l_last_level)) {
        cmpr_tmp.n_points = 0;
        { const int _e32 = cmpr_any.n_points;
        for (ic = 1; ic <= _e32; ++ic) {
          ij = (cmpr_any.index_i(ic) + (nx_full * ((cmpr_any.index_j(ic) - 1))));
          if ((sum_massflux(ij) > zero)) {
            cmpr_tmp.n_points = (cmpr_tmp.n_points + 1);
            cmpr_tmp.index_i(cmpr_tmp.n_points) = cmpr_any.index_i(ic);
            cmpr_tmp.index_j(cmpr_tmp.n_points) = cmpr_any.index_j(ic);
          }
        } }
        if ((cmpr_tmp.n_points > 0)) {
          calc_delta_tv(true, cmpr_tmp, k, k_next, dk, ij_first, ij_last, ptr(virt_temp), ptr(layer_mass), grid, fields, ptr(delta_tv));
        }
      }
      { const int _e33 = n_conv_layers;
      for (i_layr = 1; i_layr <= _e33; ++i_layr) {
        { const int _e34 = n_conv_types;
        for (i_type = 1; i_type <= _e34; ++i_type) {
          if ((par_conv(i_type, i_layr).cmpr.n_points > 0)) {
            for (int _i35 = 1; _i35 <= 2; ++_i35)
              dgdims(_i35) = plume_model_diags_step.super.ub(_i35 - (1) + 1);
            conv_sweep_compress(k, k_next, dk, max_points, ij_first, ij_last, n_fields_tot, l_to_full_level, par_conv(i_type, i_layr).cmpr, grid, turb, fields, ptr(virt_temp), ptr(virt_temp_half), ptr(layer_mass), ptr(sum_massflux), ptr(delta_tv), ptr(l_within_bl), ptr(grid_k_super), ptr(grid_next_super), ptr(env_k_fields), ptr(env_k_super), ptr(env_next_super), ptr(layer_mass_step), ptr(frac_level_step), ptr(delta_tv_cmpr), ptr(sum_massflux_cmpr), ptr(index_ij));
            if ((i_check_bad_values_cmpr > i_check_bad_none)) {
              where_string = (std::string((std::string("On input to 2nd conv_level_step call for ") + std::string(ftrim(std::string(fadjustl(std::string(draft_string))))))) + std::string("; par_conv"));
              parcel_check_bad_values(par_conv(i_type, i_layr), n_fields_tot, k, std::string(where_string));
              where_string = (std::string((std::string("On input to 2nd conv_level_step call for ") + std::string(ftrim(std::string(fadjustl(std::string(draft_string))))))) + std::string("; res_source"));
              res_source_check_bad_values(res_source(i_type, i_layr, k), n_fields_tot, k, std::string(where_string));
            }
            conv_level_step(par_conv(i_type, i_layr).cmpr.n_points, max_points, res_source(i_type, i_layr, k).cmpr.n_points, dgdims(1), dgdims(2), n_fields_tot, l_down, l_tracer, l_last_level, l_to_full_level, ptr(l_within_bl), ptr(sum_massflux_cmpr), max_ent_frac, ptr(index_ij), ij_first, ij_last, par_conv(i_type, i_layr).cmpr, k, std::string(draft_string), ptr(grid_k_super), ptr(grid_next_super), ptr(env_k_super), ptr(env_next_super), ptr(env_k_fields), ptr(layer_mass_step), ptr(frac_level_step), ptr(delta_tv_cmpr), ptr(par_conv(i_type, i_layr).par_super), ptr(par_conv(i_type, i_layr).mean_super), ptr(par_conv(i_type, i_layr).core_super), ptr(res_source(i_type, i_layr, k).res_super), ptr(res_source(i_type, i_layr, k).fields_super), ptr(res_source(i_type, i_layr, k).convcloud_super), &fields_2d(fields_2d.lb(1), fields_2d.lb(2), i_type, i_layr), draft_diags.plume_model, ptr(plume_model_diags_step.super));
            if ((i_check_bad_values_cmpr > i_check_bad_none)) {
              where_string = (std::string((std::string("On output from 2nd conv_level_step call for ") + std::string(ftrim(std::string(fadjustl(std::string(draft_string))))))) + std::string("; par_conv"));
              parcel_check_bad_values(par_conv(i_type, i_layr), n_fields_tot, k, std::string(where_string));
              where_string = (std::string((std::string("On output from 2nd conv_level_step call for ") + std::string(ftrim(std::string(fadjustl(std::string(draft_string))))))) + std::string("; res_source"));
              res_source_check_bad_values(res_source(i_type, i_layr, k), n_fields_tot, k, std::string(where_string));
            }
            { const int _e36 = par_conv(i_type, i_layr).cmpr.n_points;
            for (ic = 1; ic <= _e36; ++ic) {
              index_ic_conv(ic, i_type, i_layr) = ic;
            } }
            if ((draft_diags.plume_model.n_diags > 0)) {
              plume_model_diags_step.cmpr.n_points = par_conv(i_type, i_layr).cmpr.n_points;
              diags_super_combine(draft_diags.plume_model.n_diags_super, ptr(draft_diags.plume_model.l_weight), &index_ic_conv(1, i_type, i_layr), plume_model_diags_step, draft_diags_super.plume_model(i_type, i_layr, k));
            }
          }
        } }
      } }
      { const int _e37 = n_conv_layers;
      for (i_layr = 1; i_layr <= _e37; ++i_layr) {
        { const int _e38 = n_conv_types;
        for (i_type = 1; i_type <= _e38; ++i_type) {
          if ((par_conv(i_type, i_layr).cmpr.n_points > 0)) {
            l_reverse = false;
            fields_k_conserved_vars(par_conv(i_type, i_layr).cmpr.n_points, max_points, n_fields_tot, l_reverse, ptr(par_conv(i_type, i_layr).mean_super));
            if (l_homog_conv_bl) {
              save_parcel_bl_top(n_fields_tot, k, grid, turb, par_conv(i_type, i_layr), par_bl_top(i_type, i_layr, k));
            }
            parcel_compress(l_tracer, par_conv(i_type, i_layr));
            if ((par_conv(i_type, i_layr).cmpr.n_points > 0)) {
              if ((draft_diags.par.n_diags > 0)) {
                diags_super_alloc(par_conv(i_type, i_layr).cmpr.n_points, draft_diags.par.n_diags_super, draft_diags_super.par(i_type, i_layr, k_next));
                cmpr_copy(par_conv(i_type, i_layr).cmpr, draft_diags_super.par(i_type, i_layr, k_next).cmpr);
                grid_compress(grid, par_conv(i_type, i_layr).cmpr, nullptr, nullptr, &k_next, cm_tmp(grid_next_super.view()));
                parcel_diags_copy(n_fields_tot, draft_diags.par, par_conv(i_type, i_layr), &grid_next_super(1, i_pressure), ptr(draft_diags_super.par(i_type, i_layr, k_next).super));
              }
              l_reverse = true;
              fields_k_conserved_vars(par_conv(i_type, i_layr).cmpr.n_points, max_points, n_fields_tot, l_reverse, ptr(par_conv(i_type, i_layr).mean_super));
            }
          }
        } }
      } }
    }
  } }
  if (l_homog_conv_bl) {
    homog_conv_bl_ctl(n_conv_types, n_conv_layers, max_points, ij_first, ij_last, n_fields_tot, l_down, grid, fields, ptr(layer_mass), ptr(par_bl_top), turb, ptr(res_source));
    par_bl_top = decltype(par_bl_top)();
  }
  if ((i_check_bad_values_cmpr > i_check_bad_none)) {
    where_string = (std::string((std::string((std::string("End of conv_sweep_ctl call for ") + std::string(ftrim(std::string(fadjustl(std::string(draft_string))))))) + std::string("; "))) + std::string("res_source"));
    { const int _e39 = k_top_conv;
    for (k = k_bot_conv; k <= _e39; ++k) {
      { const int _e40 = n_conv_layers;
      for (i_layr = 1; i_layr <= _e40; ++i_layr) {
        { const int _e41 = n_conv_types;
        for (i_type = 1; i_type <= _e41; ++i_type) {
          if ((res_source(i_type, i_layr, k).cmpr.n_points > 0)) {
            res_source_check_bad_values(res_source(i_type, i_layr, k), n_fields_tot, k, std::string(where_string));
          }
        } }
      } }
    } }
  }
  { const int _e42 = n_conv_layers;
  for (i_layr = 1; i_layr <= _e42; ++i_layr) {
    { const int _e43 = n_conv_types;
    for (i_type = 1; i_type <= _e43; ++i_type) {
      cmpr_dealloc(cmpr_combined(i_type, i_layr));
    } }
  } }
  res_source_dealloc(res_source_gen);
  par_conv = decltype(par_conv)();
  return;
}

}  // namespace lfric::physics::cm
