// ukca_ddcalc (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_ddcalc.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"

namespace lfric::physics::uk {

// ukca_ddcalc (ukca_ddcalc.f90 lines 46-344)
void ukca_ddcalc(int row_length, int rows, int bl_levels, int ntype, int npft, double timestep, double* dzl_p, double* zbl_p, double* gsf_p, double* ra_p, double* rb_p, double* rc_p, int* nlev_with_ddep_p, double* zdryrt_p, int len_stashwork, double* stashwork_p) {
  using asad_mod::ndepd;
  using asad_mod::jpdd;
  using ukca_config_specification_mod::ukca_config;
  V3<double> dzl{dzl_p, 1, (row_length), 1, (rows), 1, (bl_levels)};
  V2<double> zbl{zbl_p, 1, (row_length), 1, (rows)};
  V3<double> gsf{gsf_p, 1, (row_length), 1, (rows), 1, (ntype)};
  V3<double> ra{ra_p, 1, (row_length), 1, (rows), 1, (ntype)};
  V3<double> rb{rb_p, 1, (row_length), 1, (rows), 1, (jpdd)};
  V4<double> rc{rc_p, 1, (row_length), 1, (rows), 1, (ntype), 1, (jpdd)};
  V2<int> nlev_with_ddep{nlev_with_ddep_p, 1, (row_length), 1, (rows)};
  V3<double> zdryrt{zdryrt_p, 1, (row_length), 1, (rows), 1, (jpdd)};
  V1<double> stashwork{stashwork_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_DDCALC";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int loop = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int pslevel = uninit_value<int>();
  [[maybe_unused]] int pslevel_out = uninit_value<int>();
  [[maybe_unused]] int si_start = uninit_value<int>();
  [[maybe_unused]] int si_stop = uninit_value<int>();
  [[maybe_unused]] A1<lg> plltile(1, ntype);
  [[maybe_unused]] double dd = uninit_value<double>();
  [[maybe_unused]] A2<double> layer_depth(1, row_length, 1, rows);
  [[maybe_unused]] A4<double> vd(1, row_length, 1, rows, 1, ntype, 1, jpdd);
  static double r_nodep = 1.0e40;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = jpdd;
  for (loop = 1; loop <= _e1; ++loop) {
    { const int _e2 = rows;
    for (j = 1; j <= _e2; ++j) {
      { const int _e3 = row_length;
      for (i = 1; i <= _e3; ++i) {
        zdryrt(i, j, loop) = 0.0;
      } }
    } }
  } }
  { const int _e4 = jpdd;
  for (loop = 1; loop <= _e4; ++loop) {
    { const int _e5 = ntype;
    for (n = 1; n <= _e5; ++n) {
      { const int _e6 = rows;
      for (j = 1; j <= _e6; ++j) {
        { const int _e7 = row_length;
        for (i = 1; i <= _e7; ++i) {
          vd(i, j, n, loop) = 0.0;
        } }
      } }
    } }
  } }
  if (ukca_config.l_ukca_ddep_lev1) {
    for (int _i9 = 1; _i9 <= rows; ++_i9)
      for (int _i8 = 1; _i8 <= row_length; ++_i8)
        nlev_with_ddep(_i8, _i9) = 1;
    for (int _i11 = 1; _i11 <= rows; ++_i11)
      for (int _i10 = 1; _i10 <= row_length; ++_i10)
        layer_depth(_i10, _i11) = dzl(_i10, _i11, 1);
  } else {
    { const int _e12 = rows;
    for (j = 1; j <= _e12; ++j) {
      { const int _e13 = row_length;
      for (i = 1; i <= _e13; ++i) {
        layer_depth(i, j) = dzl(i, j, 1);
        nlev_with_ddep(i, j) = 1;
      } }
    } }
    { const int _e14 = bl_levels;
    for (loop = 2; loop <= _e14; ++loop) {
      { const int _e15 = rows;
      for (j = 1; j <= _e15; ++j) {
        { const int _e16 = row_length;
        for (i = 1; i <= _e16; ++i) {
          dd = (layer_depth(i, j) + dzl(i, j, loop));
          if ((dd < zbl(i, j))) {
            layer_depth(i, j) = dd;
            nlev_with_ddep(i, j) = loop;
          }
        } }
      } }
    } }
  }
  { const int _e17 = ndepd;
  for (loop = 1; loop <= _e17; ++loop) {
    { const int _e18 = npft;
    for (n = 1; n <= _e18; ++n) {
      { const int _e19 = rows;
      for (j = 1; j <= _e19; ++j) {
        { const int _e20 = row_length;
        for (i = 1; i <= _e20; ++i) {
          if (((rc(i, j, n, loop) < r_nodep) && (gsf(i, j, n) > 0.0))) {
            vd(i, j, n, loop) = (1.0 / (((ra(i, j, n) + (2.0 * rb(i, j, loop))) + rc(i, j, n, loop))));
          }
        } }
      } }
    } }
  } }
  { const int _e21 = ndepd;
  for (loop = 1; loop <= _e21; ++loop) {
    { const int _e22 = ntype;
    for (n = (npft + 1); n <= _e22; ++n) {
      { const int _e23 = rows;
      for (j = 1; j <= _e23; ++j) {
        { const int _e24 = row_length;
        for (i = 1; i <= _e24; ++i) {
          if (((rc(i, j, n, loop) < r_nodep) && (gsf(i, j, n) > 0.0))) {
            vd(i, j, n, loop) = (1.0 / (((ra(i, j, n) + rb(i, j, loop)) + rc(i, j, n, loop))));
          }
        } }
      } }
    } }
  } }
  if (ukca_config.l_ukca_scale_ppe) {
    throw std::runtime_error("ukca_ddcalc: lines 207-211 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_enable_diag_um) {
    throw std::runtime_error("ukca_ddcalc: lines 216-272 not ported (not run in the BOMEX reference)");
  }
  { const int _e25 = ndepd;
  for (loop = 1; loop <= _e25; ++loop) {
    { const int _e26 = ntype;
    for (n = 1; n <= _e26; ++n) {
      { const int _e27 = rows;
      for (j = 1; j <= _e27; ++j) {
        { const int _e28 = row_length;
        for (i = 1; i <= _e28; ++i) {
          if ((vd(i, j, n, loop) > 0.0)) {
            zdryrt(i, j, loop) = (zdryrt(i, j, loop) + (gsf(i, j, n) * ((1.0 - std::exp((-((vd(i, j, n, loop) * timestep) / layer_depth(i, j))))))));
          }
        } }
      } }
    } }
  } }
  { const int _e29 = ndepd;
  for (loop = 1; loop <= _e29; ++loop) {
    { const int _e30 = rows;
    for (j = 1; j <= _e30; ++j) {
      { const int _e31 = row_length;
      for (i = 1; i <= _e31; ++i) {
        zdryrt(i, j, loop) = (-(std::log((1.0 - zdryrt(i, j, loop))) / timestep));
      } }
    } }
  } }
  if (ukca_config.l_enable_diag_um) {
    throw std::runtime_error("ukca_ddcalc: lines 310-339 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
