// homog_conv_bl_ctl (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/homog_conv_bl_ctl.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/homog_conv_bl.hpp"
#include "science/physics_schemes/comorph/gen/set_l_within_bl.hpp"
#include "science/physics_schemes/comorph/gen/res_source_type_mod.hpp"

namespace lfric::physics::cm {

// homog_conv_bl_ctl (homog_conv_bl_ctl.f90 lines 31-319)
void homog_conv_bl_ctl(int n_conv_types, int n_conv_layers, int max_points, int ij_first, int ij_last, int n_fields_tot, lg l_down, grid_type& grid, fields_type& fields_np1, double* layer_mass_p, parcel_type* par_bl_top_p, turb_type& turb, res_source_type* res_source_p) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using parcel_type_mod::i_massflux_d;
  V3<double> layer_mass{layer_mass_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<parcel_type> par_bl_top{par_bl_top_p, 1, (n_conv_types), 1, (n_conv_layers), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<res_source_type> res_source{res_source_p, 1, (n_conv_types), 1, (n_conv_layers), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  [[maybe_unused]] int k_max = uninit_value<int>();
  [[maybe_unused]] A2<int> index_ic;
  [[maybe_unused]] A1<lg> l_within_bl(1, max_points);
  [[maybe_unused]] A1<lg> l_above_bl(ij_first, ij_last);
  [[maybe_unused]] A2<lg> l_any(1, n_conv_types, 1, n_conv_layers);
  [[maybe_unused]] int n_above = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic_above(1, max_points);
  [[maybe_unused]] A1<int> lbz(1, 2);
  [[maybe_unused]] A1<int> ubz(1, 2);
  [[maybe_unused]] A1<int> lbh(1, 3);
  [[maybe_unused]] A1<int> ubh(1, 3);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  for (int _i1 = 1; _i1 <= 2; ++_i1)
    lbz(_i1) = turb.z_bl_top.lb(_i1 - (1) + 1);
  for (int _i2 = 1; _i2 <= 2; ++_i2)
    ubz(_i2) = turb.z_bl_top.ub(_i2 - (1) + 1);
  for (int _i3 = 1; _i3 <= 3; ++_i3)
    lbh(_i3) = grid.height_half.lb(_i3 - (1) + 1);
  for (int _i4 = 1; _i4 <= 3; ++_i4)
    ubh(_i4) = grid.height_half.ub(_i4 - (1) + 1);
  k_max = (k_bot_conv - 1);
  { const int _e5 = n_conv_layers;
  for (i_layr = 1; i_layr <= _e5; ++i_layr) {
    { const int _e6 = n_conv_types;
    for (i_type = 1; i_type <= _e6; ++i_type) {
      l_any(i_type, i_layr) = false;
      { const int _e7 = k_top_conv;
      for (k = k_bot_conv; k <= _e7; ++k) {
        if ((par_bl_top(i_type, i_layr, k).cmpr.n_points > 0)) {
          k_max = std::max<int>(k_max, k);
          l_any(i_type, i_layr) = true;
        }
      } }
    } }
  } }
  if ((k_max >= k_bot_conv)) {
    index_ic = A2<int>(ij_first, ij_last, k_bot_conv, k_max);
    { const int _e8 = k_max;
    for (k = k_bot_conv; k <= _e8; ++k) {
      { const int _e9 = ij_last;
      for (ij = ij_first; ij <= _e9; ++ij) {
        index_ic(ij, k) = 0;
      } }
    } }
    { const int _e10 = n_conv_layers;
    for (i_layr = 1; i_layr <= _e10; ++i_layr) {
      { const int _e11 = n_conv_types;
      for (i_type = 1; i_type <= _e11; ++i_type) {
        if (l_any(i_type, i_layr)) {
          { const int _e12 = k_max;
          for (k = k_bot_conv; k <= _e12; ++k) {
            if ((res_source(i_type, i_layr, k).cmpr.n_points > 0)) {
              { const int _e13 = res_source(i_type, i_layr, k).cmpr.n_points;
              for (ic = 1; ic <= _e13; ++ic) {
                i = res_source(i_type, i_layr, k).cmpr.index_i(ic);
                j = res_source(i_type, i_layr, k).cmpr.index_j(ic);
                index_ic(((nx_full * ((j - 1))) + i), k) = ic;
              } }
            }
          } }
          { const int _e14 = k_max;
          for (k = k_bot_conv; k <= _e14; ++k) {
            if ((par_bl_top(i_type, i_layr, k).cmpr.n_points > 0)) {
              homog_conv_bl(par_bl_top(i_type, i_layr, k).cmpr.n_points, n_conv_types, n_conv_layers, n_fields_tot, l_down, i_type, i_layr, k, ij_first, ij_last, ptr(index_ic), grid, fields_np1, ptr(layer_mass), ptr(lbz), ptr(ubz), ptr(turb.z_bl_top), par_bl_top(i_type, i_layr, k).cmpr, &par_bl_top(i_type, i_layr, k).par_super(par_bl_top(i_type, i_layr, k).par_super.lb(1), i_massflux_d), ptr(par_bl_top(i_type, i_layr, k).mean_super), ptr(res_source));
            }
          } }
          { const int _e15 = k_max;
          for (k = k_bot_conv; k <= _e15; ++k) {
            if ((res_source(i_type, i_layr, k).cmpr.n_points > 0)) {
              { const int _e16 = res_source(i_type, i_layr, k).cmpr.n_points;
              for (ic = 1; ic <= _e16; ++ic) {
                i = res_source(i_type, i_layr, k).cmpr.index_i(ic);
                j = res_source(i_type, i_layr, k).cmpr.index_j(ic);
                index_ic(((nx_full * ((j - 1))) + i), k) = 0;
              } }
            }
          } }
        }
      } }
    } }
    index_ic = decltype(index_ic)();
  }
  { const int _e17 = n_conv_layers;
  for (i_layr = 1; i_layr <= _e17; ++i_layr) {
    { const int _e18 = n_conv_types;
    for (i_type = 1; i_type <= _e18; ++i_type) {
      l_any(i_type, i_layr) = false;
      { const int _e19 = k_top_conv;
      for (k = k_bot_conv; k <= _e19; ++k) {
        if ((res_source(i_type, i_layr, k).cmpr.n_points > 0)) {
          l_any(i_type, i_layr) = true;
        }
      } }
    } }
  } }
  { const int _e20 = n_conv_layers;
  for (i_layr = 1; i_layr <= _e20; ++i_layr) {
    { const int _e21 = n_conv_types;
    for (i_type = 1; i_type <= _e21; ++i_type) {
      if (l_any(i_type, i_layr)) {
        { const int _e22 = ij_last;
        for (ij = ij_first; ij <= _e22; ++ij) {
          l_above_bl(ij) = false;
        } }
        { const int _e23 = k_top_conv;
        for (k = k_bot_conv; k <= _e23; ++k) {
          if ((res_source(i_type, i_layr, k).cmpr.n_points > 0)) {
            set_l_within_bl(res_source(i_type, i_layr, k).cmpr, k, ptr(lbh), ptr(ubh), ptr(grid.height_half), ptr(lbz), ptr(ubz), ptr(turb.z_bl_top), ptr(l_within_bl));
            { const int _e24 = res_source(i_type, i_layr, k).cmpr.n_points;
            for (ic = 1; ic <= _e24; ++ic) {
              if ((!l_within_bl(ic))) {
                i = res_source(i_type, i_layr, k).cmpr.index_i(ic);
                j = res_source(i_type, i_layr, k).cmpr.index_j(ic);
                ij = ((nx_full * ((j - 1))) + i);
                l_above_bl(ij) = true;
              }
            } }
          }
        } }
        { const int _e25 = k_top_conv;
        for (k = k_bot_conv; k <= _e25; ++k) {
          if ((res_source(i_type, i_layr, k).cmpr.n_points > 0)) {
            n_above = 0;
            { const int _e26 = res_source(i_type, i_layr, k).cmpr.n_points;
            for (ic = 1; ic <= _e26; ++ic) {
              i = res_source(i_type, i_layr, k).cmpr.index_i(ic);
              j = res_source(i_type, i_layr, k).cmpr.index_j(ic);
              ij = ((nx_full * ((j - 1))) + i);
              if (l_above_bl(ij)) {
                n_above = (n_above + 1);
                index_ic_above(n_above) = ic;
              }
            } }
            if ((n_above < res_source(i_type, i_layr, k).cmpr.n_points)) {
              res_source(i_type, i_layr, k).cmpr.n_points = n_above;
              if ((n_above > 0)) {
                res_source_compress(n_fields_tot, n_above, ptr(index_ic_above), res_source(i_type, i_layr, k));
              }
            }
          }
        } }
      }
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
