// diags_super_type_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/diags_super_type_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/cmpr_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/decompress.hpp"

namespace lfric::physics::cm {

// diags_super_alloc (diags_super_type_mod.f90 lines 46-67)
void diags_super_alloc(int n_points, int n_diags, diags_super_type& diags_super) {
  cmpr_alloc(diags_super.cmpr, n_points);
  diags_super.super = A2<float>(1, n_points, 1, n_diags);
  return;
}

// diags_super_init_zero (diags_super_type_mod.f90 lines 73-94)
void diags_super_init_zero(int n_diags, diags_super_type& diags_super) {
  using comorph_constants_mod::zero;
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  { const int _e1 = n_diags;
  for (i_field = 1; i_field <= _e1; ++i_field) {
    { const int _e2 = diags_super.cmpr.n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      diags_super.super(ic, i_field) = zero;
    } }
  } }
  return;
}

// diags_super_combine (diags_super_type_mod.f90 lines 767-835)
void diags_super_combine(int n_diags_super, lg* l_weight_p, int* index_ic_p, diags_super_type& diags_super_a, diags_super_type& diags_super_m) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::min_float;
  V1<lg> l_weight{l_weight_p, 1};
  V1<int> index_ic{index_ic_p, 1};
  [[maybe_unused]] A1<float> weight_a(1, diags_super_a.cmpr.n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_ds = uninit_value<int>();
  { const int _e1 = n_diags_super;
  for (i_ds = 1; i_ds <= _e1; ++i_ds) {
    if (l_weight(i_ds)) {
      { const int _e2 = diags_super_a.cmpr.n_points;
      for (ic = 1; ic <= _e2; ++ic) {
        ic2 = index_ic(ic);
        if ((diags_super_m.super(ic2, i_ds) > zero)) {
          diags_super_m.super(ic2, i_ds) = (diags_super_m.super(ic2, i_ds) + diags_super_a.super(ic, i_ds));
          weight_a(ic) = (diags_super_a.super(ic, i_ds) / fmax2(diags_super_m.super(ic2, i_ds), min_float));
        } else {
          diags_super_m.super(ic2, i_ds) = diags_super_a.super(ic, i_ds);
          weight_a(ic) = one;
        }
      } }
    } else {
      throw std::runtime_error("diags_super_combine: lines 823-829 not ported (not run in the BOMEX reference)");
    }
  } }
  return;
}

// diags_super_compute_means (diags_super_type_mod.f90 lines 180-669)
void diags_super_compute_means(int n_conv_types, int n_conv_layers, int max_points, int ij_first, int ij_last, int n_diags, int n_diags_super, lg* l_weight_p, diag_list_type* diag_list_p, diags_super_type* diags_super_p, fields_diags_type* fields_diags1_p, fields_diags_type* fields_diags2_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  V1<lg> l_weight{l_weight_p, 1};
  V1<diag_list_type> diag_list{diag_list_p, 1};
  V3<diags_super_type> diags_super{diags_super_p, 1, (n_conv_types), 1, (n_conv_layers), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  const lg l_reverse = true;
  [[maybe_unused]] A1<diags_super_type> diags_super_mean1(1, n_conv_types);
  diags_super_type diags_super_mean2;
  [[maybe_unused]] A1<int> lb(1, 5);
  [[maybe_unused]] A1<int> ub(1, 5);
  [[maybe_unused]] A1<int> index_ij(1, max_points);
  [[maybe_unused]] A2<int> index_ic2(1, max_points, 1, std::max<int>(n_conv_types, n_conv_layers));
  [[maybe_unused]] A1<int> index_ic(ij_first, ij_last);
  [[maybe_unused]] lg l_any_layr = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_any_type = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_multi_layr = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_multi_type = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int nc = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  [[maybe_unused]] int i_diag = uninit_value<int>();
  [[maybe_unused]] int i_super = uninit_value<int>();
  { const int _e1 = n_conv_types;
  for (i_type = 1; i_type <= _e1; ++i_type) {
    diags_super_mean1(i_type).super = A2<float>(1, max_points, 1, n_diags_super);
    cmpr_alloc(diags_super_mean1(i_type).cmpr, max_points);
    diags_super_mean1(i_type).cmpr.n_points = 0;
  } }
  diags_super_mean2.super = A2<float>(1, max_points, 1, n_diags_super);
  cmpr_alloc(diags_super_mean2.cmpr, max_points);
  diags_super_mean2.cmpr.n_points = 0;
  { const int _e2 = k_top_conv;
  for (k = k_bot_conv; k <= _e2; ++k) {
    { const int _e3 = n_conv_types;
    for (i_type = 1; i_type <= _e3; ++i_type) {
      diags_super_mean1(i_type).cmpr.n_points = 0;
    } }
    diags_super_mean2.cmpr.n_points = 0;
    l_any_type = false;
    l_multi_type = false;
    { const int _e4 = n_conv_types;
    for (i_type = 1; i_type <= _e4; ++i_type) {
      l_any_layr = false;
      l_multi_layr = false;
      { const int _e5 = n_conv_layers;
      for (i_layr = 1; i_layr <= _e5; ++i_layr) {
        if ((diags_super(i_type, i_layr, k).cmpr.n_points > 0)) {
          l_multi_layr = l_any_layr;
          l_any_layr = true;
        }
      } }
      if (l_any_layr) {
        l_multi_type = l_any_type;
        l_any_type = true;
        if (l_multi_layr) {
          { const int _e6 = ij_last;
          for (ij = ij_first; ij <= _e6; ++ij) {
            index_ic(ij) = 0;
          } }
          { const int _e7 = n_conv_layers;
          for (i_layr = 1; i_layr <= _e7; ++i_layr) {
            if ((diags_super(i_type, i_layr, k).cmpr.n_points > 0)) {
              { const int _e8 = diags_super(i_type, i_layr, k).cmpr.n_points;
              for (ic = 1; ic <= _e8; ++ic) {
                i = diags_super(i_type, i_layr, k).cmpr.index_i(ic);
                j = diags_super(i_type, i_layr, k).cmpr.index_j(ic);
                index_ic(((nx_full * ((j - 1))) + i)) = 1;
              } }
            }
          } }
          nc = 0;
          { const int _e9 = ij_last;
          for (ij = ij_first; ij <= _e9; ++ij) {
            if ((index_ic(ij) > 0)) {
              nc = (nc + 1);
              index_ij(nc) = ij;
            }
          } }
          diags_super_mean1(i_type).cmpr.n_points = nc;
          { const int _e10 = diags_super_mean1(i_type).cmpr.n_points;
          for (ic = 1; ic <= _e10; ++ic) {
            j = (1 + (((index_ij(ic) - 1)) / nx_full));
            i = (index_ij(ic) - (nx_full * ((j - 1))));
            diags_super_mean1(i_type).cmpr.index_i(ic) = i;
            diags_super_mean1(i_type).cmpr.index_j(ic) = j;
            index_ic(index_ij(ic)) = ic;
          } }
          { const int _e11 = n_conv_layers;
          for (i_layr = 1; i_layr <= _e11; ++i_layr) {
            if ((diags_super(i_type, i_layr, k).cmpr.n_points > 0)) {
              { const int _e12 = diags_super(i_type, i_layr, k).cmpr.n_points;
              for (ic = 1; ic <= _e12; ++ic) {
                i = diags_super(i_type, i_layr, k).cmpr.index_i(ic);
                j = diags_super(i_type, i_layr, k).cmpr.index_j(ic);
                index_ic2(ic, i_layr) = index_ic(((nx_full * ((j - 1))) + i));
              } }
            }
          } }
          { const int _e13 = n_diags_super;
          for (i_super = 1; i_super <= _e13; ++i_super) {
            { const int _e14 = diags_super_mean1(i_type).cmpr.n_points;
            for (ic = 1; ic <= _e14; ++ic) {
              diags_super_mean1(i_type).super(ic, i_super) = zero;
            } }
          } }
          { const int _e15 = n_conv_layers;
          for (i_layr = 1; i_layr <= _e15; ++i_layr) {
            if ((diags_super(i_type, i_layr, k).cmpr.n_points > 0)) {
              diags_super_combine(n_diags_super, ptr(l_weight), &index_ic2(1, i_layr), diags_super(i_type, i_layr, k), diags_super_mean1(i_type));
            }
          } }
        } else {
          { const int _e16 = n_conv_layers;
          for (i_layr = 1; i_layr <= _e16; ++i_layr) {
            if ((diags_super(i_type, i_layr, k).cmpr.n_points > 0)) {
              cmpr_copy(diags_super(i_type, i_layr, k).cmpr, diags_super_mean1(i_type).cmpr);
              { const int _e17 = n_diags_super;
              for (i_super = 1; i_super <= _e17; ++i_super) {
                { const int _e18 = diags_super(i_type, i_layr, k).cmpr.n_points;
                for (ic = 1; ic <= _e18; ++ic) {
                  diags_super_mean1(i_type).super(ic, i_super) = diags_super(i_type, i_layr, k).super(ic, i_super);
                } }
              } }
            }
          } }
        }
      }
    } }
    if (l_any_type) {
      if (l_multi_type) {
        throw std::runtime_error("diags_super_compute_means: lines 436-496 not ported (not run in the BOMEX reference)");
      } else {
        { const int _e19 = n_conv_types;
        for (i_type = 1; i_type <= _e19; ++i_type) {
          if ((diags_super_mean1(i_type).cmpr.n_points > 0)) {
            diags_super_mean2.cmpr.n_points = diags_super_mean1(i_type).cmpr.n_points;
            cmpr_copy(diags_super_mean1(i_type).cmpr, diags_super_mean2.cmpr);
            { const int _e20 = n_diags_super;
            for (i_super = 1; i_super <= _e20; ++i_super) {
              { const int _e21 = diags_super_mean1(i_type).cmpr.n_points;
              for (ic = 1; ic <= _e21; ++ic) {
                diags_super_mean2.super(ic, i_super) = diags_super_mean1(i_type).super(ic, i_super);
              } }
            } }
          }
        } }
      }
    }
    if ((diags_super_mean2.cmpr.n_points > 0)) {
      if ((fields_diags1_p != nullptr)) {
        if (((*fields_diags1_p).n_diags > 0)) {
          throw std::runtime_error("diags_super_compute_means: lines 539-565 not ported (not run in the BOMEX reference)");
        }
      }
      if ((fields_diags2_p != nullptr)) {
        if (((*fields_diags2_p).n_diags > 0)) {
          throw std::runtime_error("diags_super_compute_means: lines 572-598 not ported (not run in the BOMEX reference)");
        }
      }
      { const int _e22 = n_diags;
      for (i_diag = 1; i_diag <= _e22; ++i_diag) {
        i_super = diag_list(i_diag).pt->i_super;
        if (diag_list(i_diag).pt->request.x_y_z_lay_typ) {
          throw std::runtime_error("diags_super_compute_means: lines 616-629 not ported (not run in the BOMEX reference)");
        }
        if (diag_list(i_diag).pt->request.x_y_z_typ) {
          throw std::runtime_error("diags_super_compute_means: lines 635-645 not ported (not run in the BOMEX reference)");
        }
        if (diag_list(i_diag).pt->request.x_y_z) {
          for (int _i23 = 1; _i23 <= 3; ++_i23)
            lb(_i23) = diag_list(i_diag).pt->field_3d.lb(_i23 - (1) + 1);
          for (int _i24 = 1; _i24 <= 3; ++_i24)
            ub(_i24) = diag_list(i_diag).pt->field_3d.ub(_i24 - (1) + 1);
          decompress(diags_super_mean2.cmpr, &diags_super_mean2.super(diags_super_mean2.super.lb(1), i_super), &lb(1), &ub(1), &diag_list(i_diag).pt->field_3d(diag_list(i_diag).pt->field_3d.lb(1), diag_list(i_diag).pt->field_3d.lb(2), k));
        }
      } }
    }
  } }
  return;
}

// diags_super_scaling (diags_super_type_mod.f90 lines 100-173)
void diags_super_scaling(int n_conv_types, int n_conv_layers, int ij_first, int ij_last, float* draft_scaling_p, int n_diags_super, lg* l_weight_p, diags_super_type* diags_super_p) {
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::nx_full;
  V3<float> draft_scaling{draft_scaling_p, ij_first, (ij_last) - (ij_first) + 1, 1, (n_conv_types), 1, (n_conv_layers)};
  V1<lg> l_weight{l_weight_p, 1};
  V3<diags_super_type> diags_super{diags_super_p, 1, (n_conv_types), 1, (n_conv_layers), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  [[maybe_unused]] int i_super = uninit_value<int>();
  { const int _e1 = n_diags_super;
  for (i_super = 1; i_super <= _e1; ++i_super) {
    if (l_weight(i_super)) {
      { const int _e2 = k_top_conv;
      for (k = k_bot_conv; k <= _e2; ++k) {
        { const int _e3 = n_conv_layers;
        for (i_layr = 1; i_layr <= _e3; ++i_layr) {
          { const int _e4 = n_conv_types;
          for (i_type = 1; i_type <= _e4; ++i_type) {
            if ((diags_super(i_type, i_layr, k).cmpr.n_points > 0)) {
              { const int _e5 = diags_super(i_type, i_layr, k).cmpr.n_points;
              for (ic = 1; ic <= _e5; ++ic) {
                i = diags_super(i_type, i_layr, k).cmpr.index_i(ic);
                j = diags_super(i_type, i_layr, k).cmpr.index_j(ic);
                diags_super(i_type, i_layr, k).super(ic, i_super) = (diags_super(i_type, i_layr, k).super(ic, i_super) * draft_scaling(((nx_full * ((j - 1))) + i), i_type, i_layr));
              } }
            }
          } }
        } }
      } }
    }
  } }
  return;
}

}  // namespace lfric::physics::cm
