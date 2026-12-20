// homog_conv_bl (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/homog_conv_bl.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/res_source_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/cmpr_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/compress.hpp"
#include "science/physics_schemes/comorph/gen/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/calc_q_tot.hpp"
#include "science/physics_schemes/comorph/gen/set_cp_tot.hpp"
#include "science/physics_schemes/comorph/gen/dry_adiabat.hpp"
#include "science/physics_schemes/comorph/gen/calc_virt_temp_dry.hpp"

namespace lfric::physics::cm {

// homog_conv_bl (homog_conv_bl.f90 lines 50-928)
void homog_conv_bl(int n_points_top, int n_conv_types, int n_conv_layers, int n_fields_tot, lg l_down, int i_type, int i_layr, int k_bl_top, int ij_first, int ij_last, int* index_ic_p, grid_type& grid, fields_type& fields_np1, double* layer_mass_p, int* lbz_p, int* ubz_p, double* z_bl_top_p, cmpr_type& par_bl_top_cmpr, float* par_bl_top_massflux_p, float* par_bl_top_fields_p, res_source_type* res_source_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::n_cond_species_liq;
  using comorph_constants_mod::l_con_0;
  using comorph_constants_mod::l_sub_0;
  using comorph_constants_mod::l_cv_cloudfrac;
  using comorph_constants_mod::min_delta;
  using comorph_constants_mod::min_float;
  using comorph_constants_mod::sqrt_min_float;
  using fields_type_mod::n_fields;
  using fields_type_mod::i_qc_first;
  using fields_type_mod::i_qc_last;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_wind_u;
  using fields_type_mod::i_wind_w;
  using fields_type_mod::i_cf_first;
  using fields_type_mod::i_cf_last;
  using fields_type_mod::field_positive;
  using res_source_type_mod::n_res;
  using res_source_type_mod::i_ent;
  using res_source_type_mod::i_det;
  V2<int> index_ic{index_ic_p, ij_first, (ij_last) - (ij_first) + 1, k_bot_conv, (k_bl_top) - (k_bot_conv) + 1};
  V3<double> layer_mass{layer_mass_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V1<int> lbz{lbz_p, 1};
  V1<int> ubz{ubz_p, 1};
  V2<double> z_bl_top{z_bl_top_p, lbz(1), (ubz(1)) - (lbz(1)) + 1, lbz(2), (ubz(2)) - (lbz(2)) + 1};
  V1<float> par_bl_top_massflux{par_bl_top_massflux_p, 1};
  V2<float> par_bl_top_fields{par_bl_top_fields_p, 1, (n_points_top), 1, (n_fields_tot)};
  V3<res_source_type> res_source{res_source_p, 1, (n_conv_types), 1, (n_conv_layers), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  [[maybe_unused]] A1<float> homog_frac(1, n_points_top);
  [[maybe_unused]] A1<float> par_bl_top_q_tot(1, n_points_top);
  [[maybe_unused]] A1<float> par_bl_top_templ(1, n_points_top);
  [[maybe_unused]] A1<float> par_bl_mean_q_tot(1, n_points_top);
  [[maybe_unused]] A1<float> par_bl_mean_templ(1, n_points_top);
  [[maybe_unused]] A2<float> layer_mass_cmpr(1, n_points_top, k_bot_conv, k_bl_top);
  [[maybe_unused]] A3<float> fields_cmpr(1, n_points_top, 1, n_fields_tot, k_bot_conv, k_bl_top);
  [[maybe_unused]] A1<float> layer_mass_bl(1, n_points_top);
  [[maybe_unused]] A2<float> par_bl_mean_fields(1, n_points_top, 1, n_fields_tot);
  [[maybe_unused]] A1<float> q_cond_tot(1, n_points_top);
  [[maybe_unused]] A1<float> lat_heat_term(1, n_points_top);
  [[maybe_unused]] A1<float> pressure_k(1, n_points_top);
  [[maybe_unused]] A1<float> par_bl_top_pressure(1, n_points_top);
  [[maybe_unused]] A1<float> cp_tot(1, n_points_top);
  [[maybe_unused]] A1<float> q_tot(1, n_points_top);
  [[maybe_unused]] A1<float> temperature(1, n_points_top);
  [[maybe_unused]] A1<float> virt_temp_dry(1, n_points_top);
  [[maybe_unused]] float lc = uninit_value<float>();
  [[maybe_unused]] float fac = uninit_value<float>();
  [[maybe_unused]] A1<cmpr_type> cmpr;
  [[maybe_unused]] A2<int> index_ic_top(1, n_points_top, k_bot_conv, k_bl_top);
  [[maybe_unused]] A2<int> index_ic_res(1, n_points_top, k_bot_conv, k_bl_top);
  [[maybe_unused]] int k_half_top = uninit_value<int>();
  [[maybe_unused]] A1<int> lb(1, 3);
  [[maybe_unused]] A1<int> ub(1, 3);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int ic3 = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  cmpr = A1<cmpr_type>(k_bot_conv, k_bl_top);
  { const int _e1 = k_bl_top;
  for (k = k_bot_conv; k <= _e1; ++k) {
    cmpr(k).n_points = 0;
    { const int _e2 = n_points_top;
    for (ic = 1; ic <= _e2; ++ic) {
      i = par_bl_top_cmpr.index_i(ic);
      j = par_bl_top_cmpr.index_j(ic);
      ic2 = index_ic(((nx_full * ((j - 1))) + i), k);
      if ((ic2 > 0)) {
        cmpr(k).n_points = (cmpr(k).n_points + 1);
        index_ic_res(cmpr(k).n_points, k) = ic2;
        index_ic_top(cmpr(k).n_points, k) = ic;
      }
    } }
    if ((cmpr(k).n_points > 0)) {
      cmpr_alloc(cmpr(k), cmpr(k).n_points);
      { const int _e3 = cmpr(k).n_points;
      for (ic2 = 1; ic2 <= _e3; ++ic2) {
        ic = index_ic_top(ic2, k);
        cmpr(k).index_i(ic2) = par_bl_top_cmpr.index_i(ic);
        cmpr(k).index_j(ic2) = par_bl_top_cmpr.index_j(ic);
      } }
    }
  } }
  { const int _e4 = k_bl_top;
  for (k = k_bot_conv; k <= _e4; ++k) {
    if ((cmpr(k).n_points > 0)) {
      for (int _i5 = 1; _i5 <= 3; ++_i5)
        lb(_i5) = layer_mass.lb(_i5 - (1) + 1);
      for (int _i6 = 1; _i6 <= 3; ++_i6)
        ub(_i6) = layer_mass.ub(_i6 - (1) + 1);
      compress(cmpr(k), &lb(1), &ub(1), &layer_mass(1, 1, k), &layer_mass_cmpr(1, k));
      { const int _e7 = n_fields_tot;
      for (i_field = 1; i_field <= _e7; ++i_field) {
        for (int _i8 = 1; _i8 <= 3; ++_i8)
          lb(_i8) = fields_np1.list(i_field).pt.lb(_i8 - (1) + 1);
        for (int _i9 = 1; _i9 <= 3; ++_i9)
          ub(_i9) = fields_np1.list(i_field).pt.ub(_i9 - (1) + 1);
        compress(cmpr(k), &lb(1), &ub(1), &fields_np1.list(i_field).pt(fields_np1.list(i_field).pt.lb(1), fields_np1.list(i_field).pt.lb(2), k), &fields_cmpr(1, i_field, k));
        if (field_positive(i_field)) {
          { const int _e10 = cmpr(k).n_points;
          for (ic2 = 1; ic2 <= _e10; ++ic2) {
            fields_cmpr(ic2, i_field, k) = fmax2(fields_cmpr(ic2, i_field, k), zero);
          } }
        }
      } }
    }
  } }
  { const int _e11 = (k_bl_top - 1);
  for (k = k_bot_conv; k <= _e11; ++k) {
    if ((cmpr(k).n_points > 0)) {
      { const int _e12 = cmpr(k).n_points;
      for (ic2 = 1; ic2 <= _e12; ++ic2) {
        ic = index_ic_res(ic2, k);
        { const int _e13 = n_res;
        for (i_field = 1; i_field <= _e13; ++i_field) {
          res_source(i_type, i_layr, k).res_super(ic, i_field) = zero;
        } }
        { const int _e14 = n_fields_tot;
        for (i_field = 1; i_field <= _e14; ++i_field) {
          res_source(i_type, i_layr, k).fields_super(ic, i_field) = zero;
        } }
      } }
    }
  } }
  if (l_down) {
    k_half_top = k_bl_top;
  } else {
    k_half_top = (k_bl_top + 1);
  }
  for (int _i15 = 1; _i15 <= 3; ++_i15)
    lb(_i15) = grid.pressure_full.lb(_i15 - (1) + 1);
  for (int _i16 = 1; _i16 <= 3; ++_i16)
    ub(_i16) = grid.pressure_full.ub(_i16 - (1) + 1);
  compress(par_bl_top_cmpr, &lb(1), &ub(1), &grid.pressure_full(grid.pressure_full.lb(1), grid.pressure_full.lb(2), k_bl_top), ptr(pressure_k));
  for (int _i17 = 1; _i17 <= 3; ++_i17)
    lb(_i17) = grid.pressure_half.lb(_i17 - (1) + 1);
  for (int _i18 = 1; _i18 <= 3; ++_i18)
    ub(_i18) = grid.pressure_half.ub(_i18 - (1) + 1);
  compress(par_bl_top_cmpr, &lb(1), &ub(1), &grid.pressure_half(grid.pressure_half.lb(1), grid.pressure_half.lb(2), k_half_top), ptr(par_bl_top_pressure));
  fields_k_pressure_adjust(n_points_top, n_points_top, n_fields_tot, ptr(par_bl_top_pressure), ptr(pressure_k), ptr(par_bl_top_fields));
  k = k_bl_top;
  if ((cmpr(k).n_points > 0)) {
    { const int _e19 = cmpr(k).n_points;
    for (ic2 = 1; ic2 <= _e19; ++ic2) {
      ic = index_ic_top(ic2, k);
      ic3 = index_ic_res(ic2, k);
      i = cmpr(k).index_i(ic2);
      j = cmpr(k).index_j(ic2);
      homog_frac(ic2) = static_cast<float>((((z_bl_top(i, j) - grid.height_half(i, j, k))) / ((grid.height_half(i, j, (k + 1)) - grid.height_half(i, j, k)))));
      if (l_down) {
        fac = homog_frac(ic2);
      } else {
        fac = (one - homog_frac(ic2));
      }
      { const int _e20 = n_fields_tot;
      for (i_field = 1; i_field <= _e20; ++i_field) {
        par_bl_top_fields(ic, i_field) = ((par_bl_top_fields(ic, i_field) * par_bl_top_massflux(ic)) + (fac * res_source(i_type, i_layr, k).fields_super(ic3, i_field)));
      } }
      par_bl_top_massflux(ic) = (par_bl_top_massflux(ic) + (fac * ((res_source(i_type, i_layr, k).res_super(ic3, i_det) - res_source(i_type, i_layr, k).res_super(ic3, i_ent)))));
      fac = (one / fmax2(par_bl_top_massflux(ic), fmax2(min_float, (min_delta * res_source(i_type, i_layr, k).res_super(ic3, i_ent)))));
      { const int _e21 = n_fields_tot;
      for (i_field = 1; i_field <= _e21; ++i_field) {
        par_bl_top_fields(ic, i_field) = (par_bl_top_fields(ic, i_field) * fac);
      } }
      layer_mass_cmpr(ic2, k) = (layer_mass_cmpr(ic2, k) * homog_frac(ic2));
      fac = (one - homog_frac(ic2));
      { const int _e22 = n_res;
      for (i_field = 1; i_field <= _e22; ++i_field) {
        res_source(i_type, i_layr, k).res_super(ic3, i_field) = (res_source(i_type, i_layr, k).res_super(ic3, i_field) * fac);
      } }
      { const int _e23 = n_fields_tot;
      for (i_field = 1; i_field <= _e23; ++i_field) {
        res_source(i_type, i_layr, k).fields_super(ic3, i_field) = (res_source(i_type, i_layr, k).fields_super(ic3, i_field) * fac);
      } }
    } }
  }
  { const int _e24 = n_points_top;
  for (ic = 1; ic <= _e24; ++ic) {
    layer_mass_bl(ic) = zero;
  } }
  { const int _e25 = n_fields_tot;
  for (i_field = 1; i_field <= _e25; ++i_field) {
    { const int _e26 = n_points_top;
    for (ic = 1; ic <= _e26; ++ic) {
      par_bl_mean_fields(ic, i_field) = zero;
    } }
  } }
  { const int _e27 = k_bl_top;
  for (k = k_bot_conv; k <= _e27; ++k) {
    if ((cmpr(k).n_points > 0)) {
      { const int _e28 = cmpr(k).n_points;
      for (ic2 = 1; ic2 <= _e28; ++ic2) {
        ic = index_ic_top(ic2, k);
        layer_mass_bl(ic) = (layer_mass_bl(ic) + layer_mass_cmpr(ic2, k));
      } }
    }
  } }
  { const int _e29 = k_bl_top;
  for (k = k_bot_conv; k <= _e29; ++k) {
    if ((cmpr(k).n_points > 0)) {
      { const int _e30 = cmpr(k).n_points;
      for (ic2 = 1; ic2 <= _e30; ++ic2) {
        ic = index_ic_top(ic2, k);
        layer_mass_cmpr(ic2, k) = (layer_mass_cmpr(ic2, k) / fmax2(layer_mass_bl(ic), min_float));
      } }
    }
  } }
  { const int _e31 = k_bl_top;
  for (k = k_bot_conv; k <= _e31; ++k) {
    if ((cmpr(k).n_points > 0)) {
      { const int _e32 = i_qc_last;
      for (i_field = i_q_vap; i_field <= _e32; ++i_field) {
        { const int _e33 = cmpr(k).n_points;
        for (ic2 = 1; ic2 <= _e33; ++ic2) {
          ic = index_ic_top(ic2, k);
          par_bl_mean_fields(ic, i_field) = (par_bl_mean_fields(ic, i_field) + (fields_cmpr(ic2, i_field, k) * layer_mass_cmpr(ic2, k)));
        } }
      } }
    }
  } }
  calc_q_tot(n_points_top, n_points_top, &par_bl_top_fields(1, i_q_vap), &par_bl_top_fields(1, i_qc_first), ptr(par_bl_top_q_tot));
  calc_q_tot(n_points_top, n_points_top, &par_bl_mean_fields(1, i_q_vap), &par_bl_mean_fields(1, i_qc_first), ptr(par_bl_mean_q_tot));
  { const int _e34 = k_bl_top;
  for (k = k_bot_conv; k <= _e34; ++k) {
    if ((cmpr(k).n_points > 0)) {
      { const int _e35 = cmpr(k).n_points;
      for (ic2 = 1; ic2 <= _e35; ++ic2) {
        q_cond_tot(ic2) = zero;
      } }
      { const int _e36 = i_qc_last;
      for (i_field = i_qc_first; i_field <= _e36; ++i_field) {
        { const int _e37 = cmpr(k).n_points;
        for (ic2 = 1; ic2 <= _e37; ++ic2) {
          q_cond_tot(ic2) = (q_cond_tot(ic2) + fields_cmpr(ic2, i_field, k));
        } }
      } }
      { const int _e38 = cmpr(k).n_points;
      for (ic2 = 1; ic2 <= _e38; ++ic2) {
        ic = index_ic_top(ic2, k);
        if ((par_bl_mean_q_tot(ic) > zero)) {
          fac = (par_bl_top_q_tot(ic) / par_bl_mean_q_tot(ic));
          fields_cmpr(ic2, i_q_vap, k) = ((fields_cmpr(ic2, i_q_vap, k) * fac) + (q_cond_tot(ic2) * ((fac - one))));
        } else {
          fields_cmpr(ic2, i_q_vap, k) = par_bl_top_q_tot(ic);
        }
      } }
    }
  } }
  { const int _e39 = k_bl_top;
  for (k = k_bot_conv; k <= _e39; ++k) {
    if ((cmpr(k).n_points > 0)) {
      set_cp_tot(cmpr(k).n_points, n_points_top, &fields_cmpr(1, i_q_vap, k), &fields_cmpr(1, i_qc_first, k), ptr(cp_tot));
      { const int _e40 = cmpr(k).n_points;
      for (ic2 = 1; ic2 <= _e40; ++ic2) {
        fields_cmpr(ic2, i_temperature, k) = (fields_cmpr(ic2, i_temperature, k) * cp_tot(ic2));
      } }
      for (int _i41 = 1; _i41 <= 3; ++_i41)
        lb(_i41) = grid.pressure_full.lb(_i41 - (1) + 1);
      for (int _i42 = 1; _i42 <= 3; ++_i42)
        ub(_i42) = grid.pressure_full.ub(_i42 - (1) + 1);
      compress(cmpr(k), &lb(1), &ub(1), &grid.pressure_full(grid.pressure_full.lb(1), grid.pressure_full.lb(2), k), ptr(pressure_k));
      compress(cmpr(k), &lb(1), &ub(1), &grid.pressure_full(grid.pressure_full.lb(1), grid.pressure_full.lb(2), k_bl_top), ptr(par_bl_top_pressure));
      dry_adiabat(cmpr(k).n_points, n_points_top, ptr(pressure_k), ptr(par_bl_top_pressure), &fields_cmpr(1, i_q_vap, k), &fields_cmpr(1, i_qc_first, k), &fields_cmpr(1, i_temperature, k));
      { const int _e43 = cmpr(k).n_points;
      for (ic2 = 1; ic2 <= _e43; ++ic2) {
        ic = index_ic_top(ic2, k);
        par_bl_mean_fields(ic, i_temperature) = (par_bl_mean_fields(ic, i_temperature) + (fields_cmpr(ic2, i_temperature, k) * layer_mass_cmpr(ic2, k)));
      } }
    }
  } }
  { const int _e44 = n_points_top;
  for (ic = 1; ic <= _e44; ++ic) {
    par_bl_top_templ(ic) = zero;
    par_bl_mean_templ(ic) = zero;
  } }
  { const int _e45 = n_cond_species;
  for (i_cond = 1; i_cond <= _e45; ++i_cond) {
    i_field = ((i_qc_first - 1) + i_cond);
    if ((i_cond <= n_cond_species_liq)) {
      lc = l_con_0;
    } else {
      lc = l_sub_0;
    }
    { const int _e46 = n_points_top;
    for (ic = 1; ic <= _e46; ++ic) {
      par_bl_top_templ(ic) = (par_bl_top_templ(ic) - (par_bl_top_fields(ic, i_field) * lc));
      par_bl_mean_templ(ic) = (par_bl_mean_templ(ic) - (par_bl_mean_fields(ic, i_field) * lc));
    } }
  } }
  { const int _e47 = n_points_top;
  for (ic = 1; ic <= _e47; ++ic) {
    par_bl_top_templ(ic) = (par_bl_top_templ(ic) + par_bl_top_fields(ic, i_temperature));
    par_bl_mean_templ(ic) = (par_bl_mean_templ(ic) + par_bl_mean_fields(ic, i_temperature));
  } }
  { const int _e48 = k_bl_top;
  for (k = k_bot_conv; k <= _e48; ++k) {
    if ((cmpr(k).n_points > 0)) {
      { const int _e49 = cmpr(k).n_points;
      for (ic2 = 1; ic2 <= _e49; ++ic2) {
        lat_heat_term(ic2) = zero;
      } }
      { const int _e50 = n_cond_species;
      for (i_cond = 1; i_cond <= _e50; ++i_cond) {
        i_field = ((i_qc_first - 1) + i_cond);
        if ((i_cond <= n_cond_species_liq)) {
          lc = l_con_0;
        } else {
          lc = l_sub_0;
        }
        { const int _e51 = cmpr(k).n_points;
        for (ic2 = 1; ic2 <= _e51; ++ic2) {
          lat_heat_term(ic2) = (lat_heat_term(ic2) - (fields_cmpr(ic2, i_field, k) * lc));
        } }
      } }
      { const int _e52 = cmpr(k).n_points;
      for (ic2 = 1; ic2 <= _e52; ++ic2) {
        ic = index_ic_top(ic2, k);
        fac = (par_bl_top_templ(ic) / fmax2(par_bl_mean_templ(ic), sqrt_min_float));
        fields_cmpr(ic2, i_temperature, k) = ((fields_cmpr(ic2, i_temperature, k) * fac) + (lat_heat_term(ic2) * ((fac - one))));
      } }
      for (int _i53 = 1; _i53 <= 3; ++_i53)
        lb(_i53) = grid.pressure_full.lb(_i53 - (1) + 1);
      for (int _i54 = 1; _i54 <= 3; ++_i54)
        ub(_i54) = grid.pressure_full.ub(_i54 - (1) + 1);
      compress(cmpr(k), &lb(1), &ub(1), &grid.pressure_full(grid.pressure_full.lb(1), grid.pressure_full.lb(2), k), ptr(pressure_k));
      compress(cmpr(k), &lb(1), &ub(1), &grid.pressure_full(grid.pressure_full.lb(1), grid.pressure_full.lb(2), k_bl_top), ptr(par_bl_top_pressure));
      dry_adiabat(cmpr(k).n_points, n_points_top, ptr(par_bl_top_pressure), ptr(pressure_k), &fields_cmpr(1, i_q_vap, k), &fields_cmpr(1, i_qc_first, k), &fields_cmpr(1, i_temperature, k));
    }
  } }
  { const int _e55 = k_bl_top;
  for (k = k_bot_conv; k <= _e55; ++k) {
    if ((cmpr(k).n_points > 0)) {
      calc_q_tot(cmpr(k).n_points, n_points_top, &fields_cmpr(1, i_q_vap, k), &fields_cmpr(1, i_qc_first, k), ptr(q_tot));
      { const int _e56 = i_wind_w;
      for (i_field = i_wind_u; i_field <= _e56; ++i_field) {
        { const int _e57 = cmpr(k).n_points;
        for (ic2 = 1; ic2 <= _e57; ++ic2) {
          fields_cmpr(ic2, i_field, k) = (fields_cmpr(ic2, i_field, k) * ((one + q_tot(ic2))));
        } }
        { const int _e58 = cmpr(k).n_points;
        for (ic2 = 1; ic2 <= _e58; ++ic2) {
          ic = index_ic_top(ic2, k);
          par_bl_mean_fields(ic, i_field) = (par_bl_mean_fields(ic, i_field) + (fields_cmpr(ic2, i_field, k) * layer_mass_cmpr(ic2, k)));
        } }
      } }
    }
  } }
  { const int _e59 = k_bl_top;
  for (k = k_bot_conv; k <= _e59; ++k) {
    if ((cmpr(k).n_points > 0)) {
      { const int _e60 = i_wind_w;
      for (i_field = i_wind_u; i_field <= _e60; ++i_field) {
        { const int _e61 = cmpr(k).n_points;
        for (ic2 = 1; ic2 <= _e61; ++ic2) {
          ic = index_ic_top(ic2, k);
          fields_cmpr(ic2, i_field, k) = ((fields_cmpr(ic2, i_field, k) + par_bl_top_fields(ic, i_field)) - par_bl_mean_fields(ic, i_field));
        } }
      } }
    }
  } }
  if (l_cv_cloudfrac) {
    { const int _e62 = k_bl_top;
    for (k = k_bot_conv; k <= _e62; ++k) {
      if ((cmpr(k).n_points > 0)) {
        set_cp_tot(cmpr(k).n_points, n_points_top, &fields_cmpr(1, i_q_vap, k), &fields_cmpr(1, i_qc_first, k), ptr(cp_tot));
        { const int _e63 = cmpr(k).n_points;
        for (ic2 = 1; ic2 <= _e63; ++ic2) {
          temperature(ic2) = (fields_cmpr(ic2, i_temperature, k) / cp_tot(ic2));
        } }
        calc_virt_temp_dry(cmpr(k).n_points, ptr(temperature), &fields_cmpr(1, i_q_vap, k), ptr(virt_temp_dry));
        { const int _e64 = i_cf_last;
        for (i_field = i_cf_first; i_field <= _e64; ++i_field) {
          { const int _e65 = cmpr(k).n_points;
          for (ic2 = 1; ic2 <= _e65; ++ic2) {
            fields_cmpr(ic2, i_field, k) = (fields_cmpr(ic2, i_field, k) * virt_temp_dry(ic2));
          } }
        } }
      }
    } }
  }
  if ((n_fields_tot > n_fields)) {
    throw std::runtime_error("homog_conv_bl: lines 793-836 not ported (not run in the BOMEX reference)");
  }
  { const int _e66 = k_bl_top;
  for (k = k_bot_conv; k <= _e66; ++k) {
    if ((cmpr(k).n_points > 0)) {
      { const int _e67 = cmpr(k).n_points;
      for (ic2 = 1; ic2 <= _e67; ++ic2) {
        ic = index_ic_top(ic2, k);
        layer_mass_cmpr(ic2, k) = (layer_mass_cmpr(ic2, k) * par_bl_top_massflux(ic));
      } }
    }
  } }
  if (l_down) {
    { const int _e68 = k_bl_top;
    for (k = k_bot_conv; k <= _e68; ++k) {
      if ((cmpr(k).n_points > 0)) {
        { const int _e69 = cmpr(k).n_points;
        for (ic2 = 1; ic2 <= _e69; ++ic2) {
          ic = index_ic_res(ic2, k);
          res_source(i_type, i_layr, k).res_super(ic, i_det) = (res_source(i_type, i_layr, k).res_super(ic, i_det) + layer_mass_cmpr(ic2, k));
        } }
        { const int _e70 = n_fields_tot;
        for (i_field = 1; i_field <= _e70; ++i_field) {
          { const int _e71 = cmpr(k).n_points;
          for (ic2 = 1; ic2 <= _e71; ++ic2) {
            ic = index_ic_res(ic2, k);
            res_source(i_type, i_layr, k).fields_super(ic, i_field) = (res_source(i_type, i_layr, k).fields_super(ic, i_field) + (fields_cmpr(ic2, i_field, k) * layer_mass_cmpr(ic2, k)));
          } }
        } }
      }
    } }
  } else {
    { const int _e72 = k_bl_top;
    for (k = k_bot_conv; k <= _e72; ++k) {
      if ((cmpr(k).n_points > 0)) {
        { const int _e73 = cmpr(k).n_points;
        for (ic2 = 1; ic2 <= _e73; ++ic2) {
          ic = index_ic_res(ic2, k);
          res_source(i_type, i_layr, k).res_super(ic, i_ent) = (res_source(i_type, i_layr, k).res_super(ic, i_ent) + layer_mass_cmpr(ic2, k));
        } }
        { const int _e74 = n_fields_tot;
        for (i_field = 1; i_field <= _e74; ++i_field) {
          { const int _e75 = cmpr(k).n_points;
          for (ic2 = 1; ic2 <= _e75; ++ic2) {
            ic = index_ic_res(ic2, k);
            res_source(i_type, i_layr, k).fields_super(ic, i_field) = (res_source(i_type, i_layr, k).fields_super(ic, i_field) - (fields_cmpr(ic2, i_field, k) * layer_mass_cmpr(ic2, k)));
          } }
        } }
      }
    } }
  }
  cmpr = decltype(cmpr)();
  return;
}

}  // namespace lfric::physics::cm
