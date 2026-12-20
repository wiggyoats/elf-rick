// comorph_conv_cloud_extras (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/comorph_conv_cloud_extras.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"

namespace lfric::physics::cm {

// comorph_conv_cloud_extras (comorph_conv_cloud_extras.f90 lines 33-337)
void comorph_conv_cloud_extras(int n_conv_levels, double* rho_dry_th_p, double* rho_wet_th_p, double* r_theta_levels_p, double* r_rho_levels_p, double* cca_p, double* ccw_p, double* cca_bulk_p, double* cclwp_p, double* cca_2d_p, double* lcca_p, int* ccb_p, int* cct_p, int* lcbase_p, int* lctop_p, double* cca0_p, double* ccw0_p, double* cclwp0_p, int* ccb0_p, int* cct0_p, int* lcbase0_p) {
  using nlsizes_namelist_mod::row_length;
  using nlsizes_namelist_mod::rows;
  using nlsizes_namelist_mod::model_levels;
  using gen_phys_inputs_mod::l_mr_physics;
  using atm_fields_bounds_mod::tdims_l;
  using atm_fields_bounds_mod::tdims;
  V3<double> rho_dry_th{rho_dry_th_p, 1, (row_length), 1, (rows), 1, ((model_levels - 1))};
  V3<double> rho_wet_th{rho_wet_th_p, 1, (row_length), 1, (rows), 1, ((model_levels - 1))};
  V3<double> r_theta_levels{r_theta_levels_p, tdims_l.i_start, (tdims_l.i_end) - (tdims_l.i_start) + 1, tdims_l.j_start, (tdims_l.j_end) - (tdims_l.j_start) + 1, 0, (tdims.k_end) - (0) + 1};
  V3<double> r_rho_levels{r_rho_levels_p, tdims_l.i_start, (tdims_l.i_end) - (tdims_l.i_start) + 1, tdims_l.j_start, (tdims_l.j_end) - (tdims_l.j_start) + 1, 1, (tdims.k_end)};
  V3<double> cca{cca_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> ccw{ccw_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> cca_bulk{cca_bulk_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V2<double> cclwp{cclwp_p, 1, (row_length), 1, (rows)};
  V2<double> cca_2d{cca_2d_p, 1, (row_length), 1, (rows)};
  V2<double> lcca{lcca_p, 1, (row_length), 1, (rows)};
  V2<int> ccb{ccb_p, 1, (row_length), 1, (rows)};
  V2<int> cct{cct_p, 1, (row_length), 1, (rows)};
  V2<int> lcbase{lcbase_p, 1, (row_length), 1, (rows)};
  V2<int> lctop{lctop_p, 1, (row_length), 1, (rows)};
  V3<double> cca0{cca0_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> ccw0{ccw0_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V2<double> cclwp0{cclwp0_p, 1, (row_length), 1, (rows)};
  V2<int> ccb0{ccb0_p, 1, (row_length), 1, (rows)};
  V2<int> cct0{cct0_p, 1, (row_length), 1, (rows)};
  V2<int> lcbase0{lcbase0_p, 1, (row_length), 1, (rows)};
  [[maybe_unused]] double rhodz = uninit_value<double>();
  [[maybe_unused]] A3<lg> l_cc(1, row_length, 1, rows, 0, (n_conv_levels + 1));
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  { const int _e1 = rows;
  for (j = 1; j <= _e1; ++j) {
    { const int _e2 = row_length;
    for (i = 1; i <= _e2; ++i) {
      ccb(i, j) = 0;
      cct(i, j) = 0;
      lcbase(i, j) = 0;
      lctop(i, j) = 0;
    } }
  } }
  { const int _e3 = n_conv_levels;
  for (k = 1; k <= _e3; ++k) {
    { const int _e4 = rows;
    for (j = 1; j <= _e4; ++j) {
      { const int _e5 = row_length;
      for (i = 1; i <= _e5; ++i) {
        l_cc(i, j, k) = (cca_bulk(i, j, k) > 0.0);
      } }
    } }
  } }
  { const int _e6 = rows;
  for (j = 1; j <= _e6; ++j) {
    { const int _e7 = row_length;
    for (i = 1; i <= _e7; ++i) {
      l_cc(i, j, 0) = false;
      l_cc(i, j, (n_conv_levels + 1)) = false;
    } }
  } }
  { const int _e8 = rows;
  for (j = 1; j <= _e8; ++j) {
    { const int _e9 = n_conv_levels;
    for (k = 1; k <= _e9; ++k) {
      { const int _e10 = row_length;
      for (i = 1; i <= _e10; ++i) {
        if (l_cc(i, j, k)) {
          if ((!l_cc(i, j, (k - 1)))) {
            ccb(i, j) = k;
            if ((lcbase(i, j) == 0)) lcbase(i, j) = k;
          }
          if ((!l_cc(i, j, (k + 1)))) {
            cct(i, j) = k;
            if ((lctop(i, j) == 0)) lctop(i, j) = k;
          }
        }
      } }
    } }
  } }
  { const int _e11 = rows;
  for (j = 1; j <= _e11; ++j) {
    { const int _e12 = row_length;
    for (i = 1; i <= _e12; ++i) {
      cca_2d(i, j) = 0.0;
    } }
    { const int _e13 = n_conv_levels;
    for (k = 1; k <= _e13; ++k) {
      { const int _e14 = row_length;
      for (i = 1; i <= _e14; ++i) {
        cca_2d(i, j) = fmax2(cca_2d(i, j), cca(i, j, k));
      } }
    } }
  } }
  { const int _e15 = rows;
  for (j = 1; j <= _e15; ++j) {
    { const int _e16 = row_length;
    for (i = 1; i <= _e16; ++i) {
      if ((lcbase(i, j) > 0)) {
        lcca(i, j) = cca(i, j, lcbase(i, j));
      } else {
        lcca(i, j) = 0.0;
      }
    } }
  } }
  { const int _e17 = n_conv_levels;
  for (k = 1; k <= _e17; ++k) {
    { const int _e18 = rows;
    for (j = 1; j <= _e18; ++j) {
      { const int _e19 = row_length;
      for (i = 1; i <= _e19; ++i) {
        ccw0(i, j, k) = (ccw0(i, j, k) * cca0(i, j, k));
        ccw0(i, j, k) = fmax2(ccw0(i, j, k), ccw(i, j, k));
        cca0(i, j, k) = fmax2(cca0(i, j, k), cca(i, j, k));
        if ((ccw0(i, j, k) > 0.0)) ccw0(i, j, k) = (ccw0(i, j, k) / cca0(i, j, k));
        if ((ccw(i, j, k) > 0.0)) ccw(i, j, k) = (ccw(i, j, k) / cca(i, j, k));
      } }
    } }
  } }
  { const int _e20 = n_conv_levels;
  for (k = 1; k <= _e20; ++k) {
    { const int _e21 = rows;
    for (j = 1; j <= _e21; ++j) {
      { const int _e22 = row_length;
      for (i = 1; i <= _e22; ++i) {
        if (((cca0(i, j, k) > 0.0) || (((k >= ccb0(i, j)) && (k <= cct0(i, j)))))) {
          l_cc(i, j, k) = true;
        }
      } }
    } }
  } }
  { const int _e23 = rows;
  for (j = 1; j <= _e23; ++j) {
    { const int _e24 = n_conv_levels;
    for (k = 1; k <= _e24; ++k) {
      { const int _e25 = row_length;
      for (i = 1; i <= _e25; ++i) {
        if (l_cc(i, j, k)) {
          if ((!l_cc(i, j, (k - 1)))) ccb0(i, j) = k;
          if ((!l_cc(i, j, (k + 1)))) cct0(i, j) = k;
        }
      } }
    } }
  } }
  { const int _e26 = rows;
  for (j = 1; j <= _e26; ++j) {
    { const int _e27 = row_length;
    for (i = 1; i <= _e27; ++i) {
      if ((lcbase(i, j) > 0)) {
        if ((lcbase0(i, j) > 0)) {
          lcbase0(i, j) = std::min<int>(lcbase0(i, j), lcbase(i, j));
        } else {
          lcbase0(i, j) = lcbase(i, j);
        }
      }
    } }
  } }
  if (l_mr_physics) {
    { const int _e28 = rows;
    for (j = 1; j <= _e28; ++j) {
      { const int _e29 = row_length;
      for (i = 1; i <= _e29; ++i) {
        rhodz = (((r_rho_levels(i, j, 2) - r_theta_levels(i, j, 0))) * rho_dry_th(i, j, 1));
        cclwp(i, j) = (rhodz * ccw(i, j, 1));
        cclwp0(i, j) = (rhodz * ccw0(i, j, 1));
      } }
      { const int _e30 = n_conv_levels;
      for (k = 2; k <= _e30; ++k) {
        { const int _e31 = row_length;
        for (i = 1; i <= _e31; ++i) {
          rhodz = (((r_rho_levels(i, j, (k + 1)) - r_rho_levels(i, j, k))) * rho_dry_th(i, j, k));
          cclwp(i, j) = (cclwp(i, j) + (rhodz * ccw(i, j, k)));
          cclwp0(i, j) = (cclwp0(i, j) + (rhodz * ccw0(i, j, k)));
        } }
      } }
    } }
  } else {
    { const int _e32 = rows;
    for (j = 1; j <= _e32; ++j) {
      { const int _e33 = row_length;
      for (i = 1; i <= _e33; ++i) {
        rhodz = (((r_rho_levels(i, j, 2) - r_theta_levels(i, j, 0))) * rho_wet_th(i, j, 1));
        cclwp(i, j) = (rhodz * ccw(i, j, 1));
        cclwp0(i, j) = (rhodz * ccw0(i, j, 1));
      } }
      { const int _e34 = n_conv_levels;
      for (k = 2; k <= _e34; ++k) {
        { const int _e35 = row_length;
        for (i = 1; i <= _e35; ++i) {
          rhodz = (((r_rho_levels(i, j, (k + 1)) - r_rho_levels(i, j, k))) * rho_wet_th(i, j, k));
          cclwp(i, j) = (cclwp(i, j) + (rhodz * ccw(i, j, k)));
          cclwp0(i, j) = (cclwp0(i, j) + (rhodz * ccw0(i, j, k)));
        } }
      } }
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
