// find_cmpr_any (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/find_cmpr_any.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/cmpr_type_mod.hpp"

namespace lfric::physics::cm {

// find_cmpr_any (find_cmpr_any.f90 lines 29-224)
void find_cmpr_any(int n_updraft_layers, int n_dndraft_layers, int ij_first, int ij_last, V3<res_source_type> updraft_res_source_v, V3<res_source_type> updraft_fallback_res_source_v, V3<res_source_type> dndraft_res_source_v, V3<res_source_type> dndraft_fallback_res_source_v, cmpr_type* cmpr_any_p) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::n_updraft_types;
  using comorph_constants_mod::n_dndraft_types;
  using comorph_constants_mod::l_updraft_fallback;
  using comorph_constants_mod::l_dndraft_fallback;
  V3<res_source_type> updraft_res_source = rebase(updraft_res_source_v, 1, 1, 1);
  V3<res_source_type> updraft_fallback_res_source = rebase(updraft_fallback_res_source_v, 1, 1, 1);
  V3<res_source_type> dndraft_res_source = rebase(dndraft_res_source_v, 1, 1, 1);
  V3<res_source_type> dndraft_fallback_res_source = rebase(dndraft_fallback_res_source_v, 1, 1, 1);
  V1<cmpr_type> cmpr_any{cmpr_any_p, k_bot_conv};
  [[maybe_unused]] A1<int> index_ij(1, ((ij_last - ij_first) + 1));
  [[maybe_unused]] A1<lg> l_mask(ij_first, ij_last);
  [[maybe_unused]] lg l_any = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int nc = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  { const int _e1 = ij_last;
  for (ij = ij_first; ij <= _e1; ++ij) {
    l_mask(ij) = false;
  } }
  { const int _e2 = k_top_conv;
  for (k = k_bot_conv; k <= _e2; ++k) {
    l_any = false;
    if (((n_updraft_types > 0) && (n_updraft_layers > 0))) {
      { const int _e3 = n_updraft_layers;
      for (i_layr = 1; i_layr <= _e3; ++i_layr) {
        { const int _e4 = n_updraft_types;
        for (i_type = 1; i_type <= _e4; ++i_type) {
          nc = updraft_res_source(i_type, i_layr, k).cmpr.n_points;
          if ((nc > 0)) {
            l_any = true;
            { const int _e5 = nc;
            for (ic = 1; ic <= _e5; ++ic) {
              i = updraft_res_source(i_type, i_layr, k).cmpr.index_i(ic);
              j = updraft_res_source(i_type, i_layr, k).cmpr.index_j(ic);
              l_mask(((nx_full * ((j - 1))) + i)) = true;
            } }
          }
        } }
      } }
      if (l_updraft_fallback) {
        { const int _e6 = n_updraft_layers;
        for (i_layr = 1; i_layr <= _e6; ++i_layr) {
          { const int _e7 = n_updraft_types;
          for (i_type = 1; i_type <= _e7; ++i_type) {
            nc = updraft_fallback_res_source(i_type, i_layr, k).cmpr.n_points;
            if ((nc > 0)) {
              l_any = true;
              { const int _e8 = nc;
              for (ic = 1; ic <= _e8; ++ic) {
                i = updraft_fallback_res_source(i_type, i_layr, k).cmpr.index_i(ic);
                j = updraft_fallback_res_source(i_type, i_layr, k).cmpr.index_j(ic);
                l_mask(((nx_full * ((j - 1))) + i)) = true;
              } }
            }
          } }
        } }
      }
    }
    if (((n_dndraft_types > 0) && (n_dndraft_layers > 0))) {
      { const int _e9 = n_dndraft_layers;
      for (i_layr = 1; i_layr <= _e9; ++i_layr) {
        { const int _e10 = n_dndraft_types;
        for (i_type = 1; i_type <= _e10; ++i_type) {
          nc = dndraft_res_source(i_type, i_layr, k).cmpr.n_points;
          if ((nc > 0)) {
            l_any = true;
            { const int _e11 = nc;
            for (ic = 1; ic <= _e11; ++ic) {
              i = dndraft_res_source(i_type, i_layr, k).cmpr.index_i(ic);
              j = dndraft_res_source(i_type, i_layr, k).cmpr.index_j(ic);
              l_mask(((nx_full * ((j - 1))) + i)) = true;
            } }
          }
        } }
      } }
      if (l_dndraft_fallback) {
        { const int _e12 = n_dndraft_layers;
        for (i_layr = 1; i_layr <= _e12; ++i_layr) {
          { const int _e13 = n_dndraft_types;
          for (i_type = 1; i_type <= _e13; ++i_type) {
            nc = dndraft_fallback_res_source(i_type, i_layr, k).cmpr.n_points;
            if ((nc > 0)) {
              l_any = true;
              { const int _e14 = nc;
              for (ic = 1; ic <= _e14; ++ic) {
                i = dndraft_fallback_res_source(i_type, i_layr, k).cmpr.index_i(ic);
                j = dndraft_fallback_res_source(i_type, i_layr, k).cmpr.index_j(ic);
                l_mask(((nx_full * ((j - 1))) + i)) = true;
              } }
            }
          } }
        } }
      }
    }
    cmpr_any(k).n_points = 0;
    if (l_any) {
      { const int _e15 = ij_last;
      for (ij = ij_first; ij <= _e15; ++ij) {
        if (l_mask(ij)) {
          cmpr_any(k).n_points = (cmpr_any(k).n_points + 1);
          index_ij(cmpr_any(k).n_points) = ij;
          l_mask(ij) = false;
        }
      } }
      cmpr_alloc(cmpr_any(k), cmpr_any(k).n_points);
      { const int _e16 = cmpr_any(k).n_points;
      for (ic = 1; ic <= _e16; ++ic) {
        j = (1 + (((index_ij(ic) - 1)) / nx_full));
        i = (index_ij(ic) - (nx_full * ((j - 1))));
        cmpr_any(k).index_i(ic) = i;
        cmpr_any(k).index_j(ic) = j;
      } }
    }
  } }
  return;
}

}  // namespace lfric::physics::cm
