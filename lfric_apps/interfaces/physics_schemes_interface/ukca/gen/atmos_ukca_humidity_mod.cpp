// atmos_ukca_humidity_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "interfaces/physics_schemes_interface/ukca/gen/atmos_ukca_humidity_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "ukca/gen/lsp_subgrid.hpp"

namespace lfric::physics::uk {

// atmos_ukca_humidity (atmos_ukca_humidity_mod.f90 lines 51-221)
void atmos_ukca_humidity(int row_length, int rows, int model_levels, lg l_using_rh, lg l_using_rh_clr, lg l_using_svp, double* t_theta_levels_p, double* p_theta_levels_p, double* q_mr_p, A3<double>& qcf_mr, A3<double>& cloud_liq_frac, A3<double>& cloud_frac, A3<double>& rel_humid_frac, A3<double>& rel_humid_frac_clr, A3<double>& svp) {
  using planet_constants_mod::repsilon;
  V3<double> t_theta_levels{t_theta_levels_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> p_theta_levels{p_theta_levels_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> q_mr{q_mr_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ATMOS_UKCA_HUMIDITY";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] A3<double> qsatmr_wat;
  [[maybe_unused]] A3<double> qsatmr_ice_wat;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  qsatmr_wat = A3<double>(1, row_length, 1, rows, 1, model_levels);
  if (l_using_rh_clr) qsatmr_ice_wat = A3<double>(1, row_length, 1, rows, 1, model_levels);
  { const int _e1 = model_levels;
  for (k = 1; k <= _e1; ++k) {
    qsat_wat_mix(&qsatmr_wat(qsatmr_wat.lb(1), qsatmr_wat.lb(2), k), &t_theta_levels(1, 1, k), &p_theta_levels(1, 1, k), (row_length - (1) + 1));
    if (l_using_rh_clr) qsat(&qsatmr_ice_wat(qsatmr_ice_wat.lb(1), qsatmr_ice_wat.lb(2), k), &t_theta_levels(1, 1, k), &p_theta_levels(1, 1, k), (row_length - (1) + 1));
    if (l_using_rh) {
      for (int _i3 = rel_humid_frac.lb(2); _i3 <= rel_humid_frac.ub(2); ++_i3)
        for (int _i2 = rel_humid_frac.lb(1); _i2 <= rel_humid_frac.ub(1); ++_i2)
          rel_humid_frac(_i2, _i3, k) = (q_mr((_i2 - (rel_humid_frac.lb(1)) + (1)), (_i3 - (rel_humid_frac.lb(2)) + (1)), k) / qsatmr_wat((_i2 - (rel_humid_frac.lb(1)) + (qsatmr_wat.lb(1))), (_i3 - (rel_humid_frac.lb(2)) + (qsatmr_wat.lb(2))), k));
    }
    if (l_using_svp) {
      for (int _i5 = svp.lb(2); _i5 <= svp.ub(2); ++_i5)
        for (int _i4 = svp.lb(1); _i4 <= svp.ub(1); ++_i4)
          svp(_i4, _i5, k) = ((qsatmr_wat((_i4 - (svp.lb(1)) + (qsatmr_wat.lb(1))), (_i5 - (svp.lb(2)) + (qsatmr_wat.lb(2))), k) * p_theta_levels((_i4 - (svp.lb(1)) + (1)), (_i5 - (svp.lb(2)) + (1)), k)) / ((repsilon + (qsatmr_wat((_i4 - (svp.lb(1)) + (qsatmr_wat.lb(1))), (_i5 - (svp.lb(2)) + (qsatmr_wat.lb(2))), k) * ((1.0 - repsilon))))));
    }
  } }
  if (l_using_rh) {
    { const int _e6 = model_levels;
    for (k = 1; k <= _e6; ++k) {
      { const int _e7 = rows;
      for (j = 1; j <= _e7; ++j) {
        { const int _e8 = row_length;
        for (i = 1; i <= _e8; ++i) {
          if ((rel_humid_frac(i, j, k) < 0.0)) {
            rel_humid_frac(i, j, k) = 0.0;
          } else if ((rel_humid_frac(i, j, k) >= 1.0)) {
            rel_humid_frac(i, j, k) = 0.999;
          }
        } }
      } }
    } }
  }
  if (l_using_rh_clr) calc_clear_sky_rh(row_length, rows, model_levels, q_mr.view(), qsatmr_ice_wat.view(), qsatmr_wat.view(), qcf_mr.view(), cloud_liq_frac.view(), cloud_frac.view(), rel_humid_frac_clr.view());
  if (qsatmr_ice_wat.allocated()) qsatmr_ice_wat = decltype(qsatmr_ice_wat)();
  if (qsatmr_wat.allocated()) qsatmr_wat = decltype(qsatmr_wat)();
  if (l_using_rh_clr) {
    { const int _e9 = model_levels;
    for (k = 1; k <= _e9; ++k) {
      { const int _e10 = rows;
      for (j = 1; j <= _e10; ++j) {
        { const int _e11 = row_length;
        for (i = 1; i <= _e11; ++i) {
          if ((rel_humid_frac_clr(i, j, k) < 0.0)) {
            rel_humid_frac_clr(i, j, k) = 0.0;
          } else if ((rel_humid_frac_clr(i, j, k) >= 1.0)) {
            rel_humid_frac_clr(i, j, k) = 0.999;
          }
        } }
      } }
    } }
  }
  return;
}

// calc_clear_sky_rh (atmos_ukca_humidity_mod.f90 lines 224-321)
void calc_clear_sky_rh(int row_length, int rows, int model_levels, V3<double> q_mr_v, V3<double> qsatmr_ice_wat_v, V3<double> qsatmr_wat_v, V3<double> qcf_mr_v, V3<double> cloud_liq_frac_v, V3<double> cloud_frac_v, V3<double> rel_humid_frac_clr_v) {
  using cloud_inputs_mod::rhcrit;
  V3<double> q_mr = rebase(q_mr_v, 1, 1, 1);
  V3<double> qsatmr_ice_wat = rebase(qsatmr_ice_wat_v, 1, 1, 1);
  V3<double> qsatmr_wat = rebase(qsatmr_wat_v, 1, 1, 1);
  V3<double> qcf_mr = rebase(qcf_mr_v, 1, 1, 1);
  V3<double> cloud_liq_frac = rebase(cloud_liq_frac_v, 1, 1, 1);
  V3<double> cloud_frac = rebase(cloud_frac_v, 1, 1, 1);
  V3<double> rel_humid_frac_clr = rebase(rel_humid_frac_clr_v, 1, 1, 1);
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "CALC_CLEAR_SKY_RH";
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] A1<double> q_mr_1d;
  [[maybe_unused]] A1<double> qsatmr_ice_wat_1d;
  [[maybe_unused]] A1<double> qsatmr_wat_1d;
  [[maybe_unused]] A1<double> qcf_mr_1d;
  [[maybe_unused]] A1<double> cloud_liq_frac_1d;
  [[maybe_unused]] A1<double> cloud_frac_1d;
  [[maybe_unused]] A1<double> rhcrit_1d;
  [[maybe_unused]] A1<double> q_mr_clr_1d;
  [[maybe_unused]] A1<double> rel_humid_frac_clr_1d;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  q_mr_1d = A1<double>(1, (row_length * rows));
  qsatmr_ice_wat_1d = A1<double>(1, (row_length * rows));
  qsatmr_wat_1d = A1<double>(1, (row_length * rows));
  qcf_mr_1d = A1<double>(1, (row_length * rows));
  cloud_liq_frac_1d = A1<double>(1, (row_length * rows));
  cloud_frac_1d = A1<double>(1, (row_length * rows));
  rhcrit_1d = A1<double>(1, (row_length * rows));
  q_mr_clr_1d = A1<double>(1, (row_length * rows));
  rel_humid_frac_clr_1d = A1<double>(1, (row_length * rows));
  { const int _e1 = model_levels;
  for (k = 1; k <= _e1; ++k) {
    { std::vector<double> _rs5; int _n6 = 0;
      for (int _i4 = q_mr.lb(2); _i4 <= q_mr.ub(2); ++_i4)
        for (int _i3 = q_mr.lb(1); _i3 <= q_mr.ub(1); ++_i3)
          _rs5.push_back(q_mr(_i3, _i4, k));
      for (int _i2 = q_mr_1d.lb(1); _i2 <= q_mr_1d.ub(1); ++_i2)
        q_mr_1d(_i2) = _rs5[std::size_t(_n6++)];
    }
    { std::vector<double> _rs10; int _n11 = 0;
      for (int _i9 = qsatmr_ice_wat.lb(2); _i9 <= qsatmr_ice_wat.ub(2); ++_i9)
        for (int _i8 = qsatmr_ice_wat.lb(1); _i8 <= qsatmr_ice_wat.ub(1); ++_i8)
          _rs10.push_back(qsatmr_ice_wat(_i8, _i9, k));
      for (int _i7 = qsatmr_ice_wat_1d.lb(1); _i7 <= qsatmr_ice_wat_1d.ub(1); ++_i7)
        qsatmr_ice_wat_1d(_i7) = _rs10[std::size_t(_n11++)];
    }
    { std::vector<double> _rs15; int _n16 = 0;
      for (int _i14 = qsatmr_wat.lb(2); _i14 <= qsatmr_wat.ub(2); ++_i14)
        for (int _i13 = qsatmr_wat.lb(1); _i13 <= qsatmr_wat.ub(1); ++_i13)
          _rs15.push_back(qsatmr_wat(_i13, _i14, k));
      for (int _i12 = qsatmr_wat_1d.lb(1); _i12 <= qsatmr_wat_1d.ub(1); ++_i12)
        qsatmr_wat_1d(_i12) = _rs15[std::size_t(_n16++)];
    }
    { std::vector<double> _rs20; int _n21 = 0;
      for (int _i19 = qcf_mr.lb(2); _i19 <= qcf_mr.ub(2); ++_i19)
        for (int _i18 = qcf_mr.lb(1); _i18 <= qcf_mr.ub(1); ++_i18)
          _rs20.push_back(qcf_mr(_i18, _i19, k));
      for (int _i17 = qcf_mr_1d.lb(1); _i17 <= qcf_mr_1d.ub(1); ++_i17)
        qcf_mr_1d(_i17) = _rs20[std::size_t(_n21++)];
    }
    { std::vector<double> _rs25; int _n26 = 0;
      for (int _i24 = cloud_liq_frac.lb(2); _i24 <= cloud_liq_frac.ub(2); ++_i24)
        for (int _i23 = cloud_liq_frac.lb(1); _i23 <= cloud_liq_frac.ub(1); ++_i23)
          _rs25.push_back(cloud_liq_frac(_i23, _i24, k));
      for (int _i22 = cloud_liq_frac_1d.lb(1); _i22 <= cloud_liq_frac_1d.ub(1); ++_i22)
        cloud_liq_frac_1d(_i22) = _rs25[std::size_t(_n26++)];
    }
    { std::vector<double> _rs30; int _n31 = 0;
      for (int _i29 = cloud_frac.lb(2); _i29 <= cloud_frac.ub(2); ++_i29)
        for (int _i28 = cloud_frac.lb(1); _i28 <= cloud_frac.ub(1); ++_i28)
          _rs30.push_back(cloud_frac(_i28, _i29, k));
      for (int _i27 = cloud_frac_1d.lb(1); _i27 <= cloud_frac_1d.ub(1); ++_i27)
        cloud_frac_1d(_i27) = _rs30[std::size_t(_n31++)];
    }
    for (int _i32 = rhcrit_1d.lb(1); _i32 <= rhcrit_1d.ub(1); ++_i32)
      rhcrit_1d(_i32) = rhcrit[k];
    lsp_qclear_64b(ptr(q_mr_1d), ptr(qsatmr_ice_wat_1d), ptr(qsatmr_wat_1d), ptr(qcf_mr_1d), ptr(cloud_liq_frac_1d), ptr(cloud_frac_1d), ptr(rhcrit_1d), ptr(q_mr_clr_1d), q_mr_1d.size());
    for (int _i33 = rel_humid_frac_clr_1d.lb(1); _i33 <= rel_humid_frac_clr_1d.ub(1); ++_i33)
      rel_humid_frac_clr_1d(_i33) = (q_mr_clr_1d((_i33 - (rel_humid_frac_clr_1d.lb(1)) + (q_mr_clr_1d.lb(1)))) / qsatmr_wat_1d((_i33 - (rel_humid_frac_clr_1d.lb(1)) + (qsatmr_wat_1d.lb(1)))));
    { std::vector<double> _rs37; int _n38 = 0;
      for (int _i36 = rel_humid_frac_clr_1d.lb(1); _i36 <= rel_humid_frac_clr_1d.ub(1); ++_i36)
        _rs37.push_back(rel_humid_frac_clr_1d(_i36));
      for (int _i35 = rel_humid_frac_clr.lb(2); _i35 <= rel_humid_frac_clr.ub(2); ++_i35)
        for (int _i34 = rel_humid_frac_clr.lb(1); _i34 <= rel_humid_frac_clr.ub(1); ++_i34)
          rel_humid_frac_clr(_i34, _i35, k) = _rs37[std::size_t(_n38++)];
    }
  } }
  rel_humid_frac_clr_1d = decltype(rel_humid_frac_clr_1d)();
  q_mr_clr_1d = decltype(q_mr_clr_1d)();
  rhcrit_1d = decltype(rhcrit_1d)();
  cloud_frac_1d = decltype(cloud_frac_1d)();
  cloud_liq_frac_1d = decltype(cloud_liq_frac_1d)();
  qcf_mr_1d = decltype(qcf_mr_1d)();
  qsatmr_wat_1d = decltype(qsatmr_wat_1d)();
  qsatmr_ice_wat_1d = decltype(qsatmr_ice_wat_1d)();
  q_mr_1d = decltype(q_mr_1d)();
  return;
}

}  // namespace lfric::physics::uk
