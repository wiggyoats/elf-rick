// par_gen_distinct_layers (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/par_gen_distinct_layers.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/parcel_type_mod.hpp"

namespace lfric::physics::cm {

// par_gen_distinct_layers (par_gen_distinct_layers.f90 lines 33-318)
void par_gen_distinct_layers(lg l_down, lg l_tracer, int ij_first, int ij_last, int n_conv_types, int& n_conv_layers, parcel_type* par_gen_tmp_p, A3<parcel_type>& par_gen) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::k_top_init;
  V2<parcel_type> par_gen_tmp{par_gen_tmp_p, 1, (n_conv_types), k_bot_conv, (k_top_init) - (k_bot_conv) + 1};
  [[maybe_unused]] A1<int> i_layr_ij(ij_first, ij_last);
  [[maybe_unused]] A2<i_layr_type> i_layr_cmpr(1, n_conv_types, k_bot_conv, k_top_conv);
  [[maybe_unused]] A1<lg> l_mass_source(ij_first, ij_last);
  [[maybe_unused]] int k_first = uninit_value<int>();
  [[maybe_unused]] int k_last = uninit_value<int>();
  [[maybe_unused]] int dk = uninit_value<int>();
  [[maybe_unused]] int k_next = uninit_value<int>();
  [[maybe_unused]] lg l_multi_layer = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int n_points = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  { const int _e1 = ij_last;
  for (ij = ij_first; ij <= _e1; ++ij) {
    l_mass_source(ij) = false;
  } }
  if (l_down) {
    k_first = k_top_init;
    k_last = k_bot_conv;
    dk = (-1);
  } else {
    k_first = k_bot_conv;
    k_last = k_top_init;
    dk = 1;
  }
  n_conv_layers = 0;
  { const int _e2 = n_conv_types;
  for (i_type = 1; i_type <= _e2; ++i_type) {
    { const int _e3 = ij_last;
    for (ij = ij_first; ij <= _e3; ++ij) {
      i_layr_ij(ij) = 1;
    } }
    { const int _e4 = k_last; const int _s5 = dk;
    for (k = k_first; _s5 > 0 ? k <= _e4 : k >= _e4; k += _s5) {
      if ((par_gen_tmp(i_type, k).cmpr.n_points > 0)) {
        k_next = (k + dk);
        i_layr_cmpr(i_type, k).i = A1<int>(1, par_gen_tmp(i_type, k).cmpr.n_points);
        { const int _e6 = par_gen_tmp(i_type, k).cmpr.n_points;
        for (ic = 1; ic <= _e6; ++ic) {
          i = par_gen_tmp(i_type, k).cmpr.index_i(ic);
          j = par_gen_tmp(i_type, k).cmpr.index_j(ic);
          ij = ((((j - 1)) * nx_full) + i);
          i_layr_cmpr(i_type, k).i(ic) = i_layr_ij(ij);
          l_mass_source(ij) = true;
        } }
        if ((!(k == k_last))) {
          if ((par_gen_tmp(i_type, k_next).cmpr.n_points > 0)) {
            { const int _e7 = par_gen_tmp(i_type, k_next).cmpr.n_points;
            for (ic = 1; ic <= _e7; ++ic) {
              i = par_gen_tmp(i_type, k_next).cmpr.index_i(ic);
              j = par_gen_tmp(i_type, k_next).cmpr.index_j(ic);
              ij = ((((j - 1)) * nx_full) + i);
              l_mass_source(ij) = false;
            } }
          }
        }
        { const int _e8 = par_gen_tmp(i_type, k).cmpr.n_points;
        for (ic = 1; ic <= _e8; ++ic) {
          i = par_gen_tmp(i_type, k).cmpr.index_i(ic);
          j = par_gen_tmp(i_type, k).cmpr.index_j(ic);
          ij = ((((j - 1)) * nx_full) + i);
          if (l_mass_source(ij)) {
            i_layr_ij(ij) = (i_layr_ij(ij) + 1);
            l_mass_source(ij) = false;
          }
        } }
      }
    } }
    n_conv_layers = std::max<int>(n_conv_layers, ([&]() { int _sum10 = -std::numeric_limits<int>::max(); for (int _i9 = ij_first; _i9 <= ij_last; ++_i9)  _sum10 = std::max<int>(_sum10, (i_layr_ij(_i9))); return _sum10; }() - 1));
  } }
  if ((n_conv_layers > 0)) {
    par_gen = A3<parcel_type>(1, n_conv_types, 1, n_conv_layers, k_bot_conv, k_top_conv);
    { const int _e11 = k_top_conv;
    for (k = k_bot_conv; k <= _e11; ++k) {
      { const int _e12 = n_conv_layers;
      for (i_layr = 1; i_layr <= _e12; ++i_layr) {
        { const int _e13 = n_conv_types;
        for (i_type = 1; i_type <= _e13; ++i_type) {
          par_gen(i_type, i_layr, k).cmpr.n_points = 0;
        } }
      } }
    } }
    { const int _e14 = k_last; const int _s15 = dk;
    for (k = k_first; _s15 > 0 ? k <= _e14 : k >= _e14; k += _s15) {
      { const int _e16 = n_conv_types;
      for (i_type = 1; i_type <= _e16; ++i_type) {
        if ((par_gen_tmp(i_type, k).cmpr.n_points > 0)) {
          l_multi_layer = false;
          { const int _e17 = par_gen_tmp(i_type, k).cmpr.n_points;
          for (ic = 1; ic <= _e17; ++ic) {
            if ((!(i_layr_cmpr(i_type, k).i(ic) == i_layr_cmpr(i_type, k).i(1)))) {
              l_multi_layer = true;
              goto over_n_points_exit;
            }
          } }
          over_n_points_exit:;
          if (l_multi_layer) {
            index_ic = A1<int>(1, par_gen_tmp(i_type, k).cmpr.n_points);
            { const int _e22 = [&]() { int _sum21 = -std::numeric_limits<int>::max(); for (int _i20 = i_layr_cmpr(i_type, k).i.lb(1); _i20 <= i_layr_cmpr(i_type, k).i.ub(1); ++_i20)  _sum21 = std::max<int>(_sum21, (i_layr_cmpr(i_type, k).i(_i20))); return _sum21; }();
            for (i_layr = [&]() { int _sum19 = std::numeric_limits<int>::max(); for (int _i18 = i_layr_cmpr(i_type, k).i.lb(1); _i18 <= i_layr_cmpr(i_type, k).i.ub(1); ++_i18)  _sum19 = std::min<int>(_sum19, (i_layr_cmpr(i_type, k).i(_i18))); return _sum19; }(); i_layr <= _e22; ++i_layr) {
              n_points = 0;
              { const int _e23 = par_gen_tmp(i_type, k).cmpr.n_points;
              for (ic = 1; ic <= _e23; ++ic) {
                if ((i_layr_cmpr(i_type, k).i(ic) == i_layr)) {
                  n_points = (n_points + 1);
                  index_ic(n_points) = ic;
                }
              } }
              if ((n_points > 0)) {
                par_gen(i_type, i_layr, k).cmpr.n_points = n_points;
                parcel_alloc(l_tracer, n_points, par_gen(i_type, i_layr, k));
                parcel_copy(l_tracer, par_gen_tmp(i_type, k), par_gen(i_type, i_layr, k), ptr(index_ic));
              }
            } }
            index_ic = decltype(index_ic)();
          } else {
            i_layr = i_layr_cmpr(i_type, k).i(1);
            n_points = par_gen_tmp(i_type, k).cmpr.n_points;
            par_gen(i_type, i_layr, k).cmpr.n_points = n_points;
            parcel_alloc(l_tracer, n_points, par_gen(i_type, i_layr, k));
            parcel_copy(l_tracer, par_gen_tmp(i_type, k), par_gen(i_type, i_layr, k), nullptr);
          }
          i_layr_cmpr(i_type, k).i = decltype(i_layr_cmpr(i_type, k).i)();
        }
      } }
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
