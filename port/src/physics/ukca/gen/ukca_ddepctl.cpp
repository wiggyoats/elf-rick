// ukca_ddepctl (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_ddepctl.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/gen/ukca_aerod.hpp"
#include "physics/ukca/gen/ukca_surfddr.hpp"
#include "physics/ukca/gen/ukca_ddcalc.hpp"

namespace lfric::physics::uk {

// ukca_ddepctl (ukca_ddepctl.f90 lines 49-287)
void ukca_ddepctl(int row_length, int rows, int bl_levels, int ntype, int npft, int land_points, int* land_index_p, int* tile_pts_p, int* tile_index_p, double timestep, double* sinlat_p, V2<double> frac_types_v, double* t_surf_p, double* p_surf_p, double* dzl_p, double* zbl_p, double* surf_hf_p, double* u_s_p, double* rh_p, double* stcon_p, double* soilmc_lp_p, double* fland_p, double* seaice_frac_p, double* laift_lp_p, double* canhtft_lp_p, double* z0tile_lp_p, double* t0tile_lp_p, int* nlev_with_ddep_p, double* zdryrt_p, int len_stashwork, double* stashwork_p) {
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_constants_mod::tfs;
  using ukca_config_constants_mod::rho_water;
  using asad_mod::jpdd;
  V1<int> land_index{land_index_p, 1};
  V1<int> tile_pts{tile_pts_p, 1};
  V2<int> tile_index{tile_index_p, 1, (land_points), 1, (ntype)};
  V2<double> sinlat{sinlat_p, 1, (row_length), 1, (rows)};
  V2<double> frac_types = rebase(frac_types_v, 1, 1);
  V2<double> t_surf{t_surf_p, 1, (row_length), 1, (rows)};
  V2<double> p_surf{p_surf_p, 1, (row_length), 1, (rows)};
  V3<double> dzl{dzl_p, 1, (row_length), 1, (rows), 1, (bl_levels)};
  V2<double> zbl{zbl_p, 1, (row_length), 1, (rows)};
  V2<double> surf_hf{surf_hf_p, 1, (row_length), 1, (rows)};
  V2<double> u_s{u_s_p, 1, (row_length), 1, (rows)};
  V2<double> rh{rh_p, 1, (row_length), 1, (rows)};
  V3<double> stcon{stcon_p, 1, (row_length), 1, (rows), 1, (npft)};
  V1<double> soilmc_lp{soilmc_lp_p, 1};
  V1<double> fland{fland_p, 1};
  V2<double> seaice_frac{seaice_frac_p, 1, (row_length), 1, (rows)};
  V2<double> laift_lp{laift_lp_p, 1, (land_points), 1, (npft)};
  V2<double> canhtft_lp{canhtft_lp_p, 1, (land_points), 1, (npft)};
  V2<double> z0tile_lp{z0tile_lp_p, 1, (land_points), 1, (ntype)};
  V2<double> t0tile_lp{t0tile_lp_p, 1, (land_points), 1, (ntype)};
  V2<int> nlev_with_ddep{nlev_with_ddep_p, 1, (row_length), 1, (rows)};
  V3<double> zdryrt{zdryrt_p, 1, (row_length), 1, (rows), 1, (jpdd)};
  V1<double> stashwork{stashwork_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_DDEPCTL";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int lake = uninit_value<int>();
  [[maybe_unused]] double seafrac = uninit_value<double>();
  [[maybe_unused]] double lftotal = uninit_value<double>();
  [[maybe_unused]] A2<double> smr(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> land_fraction(1, row_length, 1, rows);
  [[maybe_unused]] A3<double> lai_ft(1, row_length, 1, rows, 1, npft);
  [[maybe_unused]] A3<double> canht_ft(1, row_length, 1, rows, 1, npft);
  [[maybe_unused]] A3<double> z0tile(1, row_length, 1, rows, 1, ntype);
  [[maybe_unused]] A3<double> t0tile(1, row_length, 1, rows, 1, ntype);
  [[maybe_unused]] A2<double> o3_stom_frac(1, row_length, 1, rows);
  [[maybe_unused]] A3<double> resa(1, row_length, 1, rows, 1, ntype);
  [[maybe_unused]] A3<double> rb(1, row_length, 1, rows, 1, jpdd);
  [[maybe_unused]] A4<double> rc(1, row_length, 1, rows, 1, ntype, 1, jpdd);
  [[maybe_unused]] A3<double> gsf(1, row_length, 1, rows, 1, ntype);
  [[maybe_unused]] A2<double> so4_vd(1, row_length, 1, rows);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i2 = 1; _i2 <= rows; ++_i2)
    for (int _i1 = 1; _i1 <= row_length; ++_i1)
      land_fraction(_i1, _i2) = 0.0;
  for (int _i4 = 1; _i4 <= rows; ++_i4)
    for (int _i3 = 1; _i3 <= row_length; ++_i3)
      smr(_i3, _i4) = 0.0;
  for (int _i7 = 1; _i7 <= npft; ++_i7)
    for (int _i6 = 1; _i6 <= rows; ++_i6)
      for (int _i5 = 1; _i5 <= row_length; ++_i5)
        lai_ft(_i5, _i6, _i7) = 0.0;
  for (int _i10 = 1; _i10 <= npft; ++_i10)
    for (int _i9 = 1; _i9 <= rows; ++_i9)
      for (int _i8 = 1; _i8 <= row_length; ++_i8)
        canht_ft(_i8, _i9, _i10) = 0.0;
  for (int _i13 = 1; _i13 <= ntype; ++_i13)
    for (int _i12 = 1; _i12 <= rows; ++_i12)
      for (int _i11 = 1; _i11 <= row_length; ++_i11)
        z0tile(_i11, _i12, _i13) = 0.0;
  for (int _i16 = 1; _i16 <= ntype; ++_i16)
    for (int _i15 = 1; _i15 <= rows; ++_i15)
      for (int _i14 = 1; _i14 <= row_length; ++_i14)
        t0tile(_i14, _i15, _i16) = 0.0;
  for (int _i19 = 1; _i19 <= ntype; ++_i19)
    for (int _i18 = 1; _i18 <= rows; ++_i18)
      for (int _i17 = 1; _i17 <= row_length; ++_i17)
        gsf(_i17, _i18, _i19) = 0.0;
  { const int _e20 = land_points;
  for (l = 1; l <= _e20; ++l) {
    j = ((((land_index(l) - 1)) / row_length) + 1);
    i = (land_index(l) - (((j - 1)) * row_length));
    smr(i, j) = (soilmc_lp(l) / ((ukca_config.dzsoil_layer1 * rho_water)));
    land_fraction(i, j) = fland(l);
  } }
  { const int _e21 = npft;
  for (m = 1; m <= _e21; ++m) {
    { const int _e22 = tile_pts(m);
    for (n = 1; n <= _e22; ++n) {
      l = tile_index(n, m);
      j = ((((land_index(l) - 1)) / row_length) + 1);
      i = (land_index(l) - (((j - 1)) * row_length));
      lai_ft(i, j, m) = laift_lp(l, m);
      canht_ft(i, j, m) = canhtft_lp(l, m);
    } }
  } }
  { const int _e23 = ntype;
  for (m = 1; m <= _e23; ++m) {
    { const int _e24 = tile_pts(m);
    for (n = 1; n <= _e24; ++n) {
      l = tile_index(n, m);
      j = ((((land_index(l) - 1)) / row_length) + 1);
      i = (land_index(l) - (((j - 1)) * row_length));
      z0tile(i, j, m) = z0tile_lp(l, m);
      t0tile(i, j, m) = t0tile_lp(l, m);
      gsf(i, j, m) = frac_types(l, m);
    } }
  } }
  lake = ukca_config.i_lake;
  { const int _e25 = rows;
  for (k = 1; k <= _e25; ++k) {
    { const int _e26 = row_length;
    for (i = 1; i <= _e26; ++i) {
      if ((gsf(i, k, lake) == 1.0)) land_fraction(i, k) = 0.0;
      seafrac = (1.0 - land_fraction(i, k));
      if (((land_fraction(i, k) < 1.0) && (gsf(i, k, lake) < 1.0))) {
        gsf(i, k, lake) = seafrac;
        if ((land_fraction(i, k) > 0.0)) {
          lftotal = 0.0;
          n = 0;
          { const int _e27 = ntype;
          for (j = 1; j <= _e27; ++j) {
            n = (n + 1);
            if ((j == lake)) continue;
            lftotal = (lftotal + gsf(i, k, n));
          } }
          n = 0;
          { const int _e28 = ntype;
          for (j = 1; j <= _e28; ++j) {
            n = (n + 1);
            if ((j == lake)) continue;
            gsf(i, k, n) = ((gsf(i, k, n) * land_fraction(i, k)) / lftotal);
          } }
        }
      }
      if ((seaice_frac(i, k) > 0.0)) {
        gsf(i, k, lake) = (((1.0 - seaice_frac(i, k))) * seafrac);
        gsf(i, k, ntype) = (gsf(i, k, ntype) + (seaice_frac(i, k) * seafrac));
      }
    } }
  } }
  { const int _e29 = ntype;
  for (n = 1; n <= _e29; ++n) {
    { const int _e30 = rows;
    for (k = 1; k <= _e30; ++k) {
      { const int _e31 = row_length;
      for (i = 1; i <= _e31; ++i) {
        if ((t0tile(i, k, n) < 100.0)) t0tile(i, k, n) = t_surf(i, k);
      } }
    } }
  } }
  { const int _e32 = rows;
  for (k = 1; k <= _e32; ++k) {
    { const int _e33 = row_length;
    for (i = 1; i <= _e33; ++i) {
      if ((seaice_frac(i, k) > 0.0)) {
        t0tile(i, k, lake) = tfs;
      }
    } }
  } }
  ukca_aerod(row_length, rows, ntype, npft, lake, ptr(t_surf), ptr(p_surf), ptr(surf_hf), ptr(u_s), ptr(canht_ft), ptr(gsf), ptr(zbl), ptr(z0tile), ptr(resa), ptr(rb), ptr(so4_vd));
  ukca_surfddr(row_length, rows, ntype, npft, ptr(sinlat), ptr(t_surf), ptr(p_surf), ptr(rh), ptr(smr), ptr(u_s), ptr(gsf), ptr(stcon), ptr(t0tile), ptr(lai_ft), ptr(so4_vd), ptr(rc), ptr(o3_stom_frac));
  ukca_ddcalc(row_length, rows, bl_levels, ntype, npft, timestep, ptr(dzl), ptr(zbl), ptr(gsf), ptr(resa), ptr(rb), ptr(rc), ptr(nlev_with_ddep), ptr(zdryrt), len_stashwork, ptr(stashwork));
  return;
}

}  // namespace lfric::physics::uk
