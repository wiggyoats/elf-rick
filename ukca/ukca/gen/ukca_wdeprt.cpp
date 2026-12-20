// ukca_wdeprt (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_wdeprt.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/gen/vectlib_mod.hpp"

namespace lfric::physics::uk {

// ukca_wdeprt (ukca_wdeprt.f90 lines 52-245)
void ukca_wdeprt(int p_fieldda, int model_levels, double* drain_p, double* crain_p, double* t_p, double* lat_p, double tstep, double* wetrt_p, double* h_plus_2d_arr_p) {
  using asad_mod::ddhr;
  using asad_mod::dhr;
  using asad_mod::kd298;
  using asad_mod::k298;
  using asad_mod::jpdw;
  using ukca_config_constants_mod::rmol;
  V2<double> drain{drain_p, 1, (p_fieldda), 1, (model_levels)};
  V2<double> crain{crain_p, 1, (p_fieldda), 1, (model_levels)};
  V2<double> t{t_p, 1, (p_fieldda), 1, (model_levels)};
  V1<double> lat{lat_p, 1};
  V3<double> wetrt{wetrt_p, 1, (p_fieldda), 1, (model_levels), 1, (jpdw)};
  V2<double> h_plus_2d_arr{h_plus_2d_arr_p, 1, (p_fieldda), 1, (model_levels)};
  const double fac = 0.1;
  const double fc = 0.3;
  const double csca = 4.7;
  const double dsca = 2.4;
  const double clw = 1.0e-6;
  const double nlat = 65.0;
  const double slat = (-65.0);
  const double tmax = 273.15;
  const double tmin = 253.15;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_WDEPRT";
  [[maybe_unused]] int first_point = uninit_value<int>();
  [[maybe_unused]] int last_point = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int ns = uninit_value<int>();
  [[maybe_unused]] double rgas = uninit_value<double>();
  [[maybe_unused]] A2<double> tmp1(1, p_fieldda, 1, model_levels);
  [[maybe_unused]] double tmp2 = uninit_value<double>();
  [[maybe_unused]] double kaq = uninit_value<double>();
  [[maybe_unused]] double rdw = uninit_value<double>();
  [[maybe_unused]] double flim = uninit_value<double>();
  [[maybe_unused]] A3<double> rwcon(1, p_fieldda, 1, model_levels, 1, jpdw);
  [[maybe_unused]] A3<double> rwdyn(1, p_fieldda, 1, model_levels, 1, jpdw);
  [[maybe_unused]] A3<double> hcoef(1, p_fieldda, 1, model_levels, 1, jpdw);
  [[maybe_unused]] A3<double> faq(1, p_fieldda, 1, model_levels, 1, jpdw);
  [[maybe_unused]] A2<double> ddrain(1, p_fieldda, 1, model_levels);
  [[maybe_unused]] A2<double> ccrain(1, p_fieldda, 1, model_levels);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] A3<double> rcw(1, p_fieldda, 1, model_levels, 1, jpdw);
  [[maybe_unused]] A3<double> tmp4(1, p_fieldda, 1, model_levels, 1, jpdw);
  [[maybe_unused]] A3<double> tmp5(1, p_fieldda, 1, model_levels, 1, jpdw);
  [[maybe_unused]] A3<double> rcw_out(1, p_fieldda, 1, model_levels, 1, jpdw);
  [[maybe_unused]] A3<double> tmp4_out(1, p_fieldda, 1, model_levels, 1, jpdw);
  [[maybe_unused]] A3<double> tmp5_out(1, p_fieldda, 1, model_levels, 1, jpdw);
  first_point = 1;
  last_point = p_fieldda;
  rgas = (rmol / 100.0);
  flim = 0.0;
  for (int _i3 = 1; _i3 <= jpdw; ++_i3)
    for (int _i2 = 1; _i2 <= model_levels; ++_i2)
      for (int _i1 = 1; _i1 <= p_fieldda; ++_i1)
        wetrt(_i1, _i2, _i3) = 0.0;
  for (int _i6 = 1; _i6 <= jpdw; ++_i6)
    for (int _i5 = 1; _i5 <= model_levels; ++_i5)
      for (int _i4 = 1; _i4 <= p_fieldda; ++_i4)
        rwdyn(_i4, _i5, _i6) = 0.0;
  for (int _i9 = 1; _i9 <= jpdw; ++_i9)
    for (int _i8 = 1; _i8 <= model_levels; ++_i8)
      for (int _i7 = 1; _i7 <= p_fieldda; ++_i7)
        rwcon(_i7, _i8, _i9) = 0.0;
  for (int _i11 = 1; _i11 <= model_levels; ++_i11)
    for (int _i10 = 1; _i10 <= p_fieldda; ++_i10)
      ddrain(_i10, _i11) = drain(_i10, _i11);
  for (int _i13 = 1; _i13 <= model_levels; ++_i13)
    for (int _i12 = 1; _i12 <= p_fieldda; ++_i12)
      ccrain(_i12, _i13) = crain(_i12, _i13);
  { const int _e14 = model_levels;
  for (k = 1; k <= _e14; ++k) {
    { const int _e15 = last_point;
    for (i = first_point; i <= _e15; ++i) {
      tmp1(i, k) = (((298.0 - t(i, k))) / ((t(i, k) * 298.0)));
    } }
  } }
  { const int _e16 = jpdw;
  for (ns = 1; ns <= _e16; ++ns) {
    { const int _e17 = model_levels;
    for (k = 1; k <= _e17; ++k) {
      { const int _e18 = last_point;
      for (i = first_point; i <= _e18; ++i) {
        tmp5(i, k, ns) = (ddhr(ns, 1) * tmp1(i, k));
        tmp4(i, k, ns) = (dhr(ns) * tmp1(i, k));
      } }
    } }
  } }
  exp_v((*cm_tmp(((jpdw * model_levels) * p_fieldda))), ptr(tmp5), ptr(tmp5_out));
  exp_v((*cm_tmp(((jpdw * model_levels) * p_fieldda))), ptr(tmp4), ptr(tmp4_out));
  { const int _e19 = jpdw;
  for (ns = 1; ns <= _e19; ++ns) {
    { const int _e20 = model_levels;
    for (k = 1; k <= _e20; ++k) {
      { const int _e21 = last_point;
      for (i = first_point; i <= _e21; ++i) {
        kaq = (kd298(ns, 1) * tmp5_out(i, k, ns));
        hcoef(i, k, ns) = ((k298(ns) * tmp4_out(i, k, ns)) * ((1.0 + (kaq / h_plus_2d_arr(i, k)))));
        tmp2 = (((clw * hcoef(i, k, ns)) * rgas) * t(i, k));
        faq(i, k, ns) = (tmp2 / ((1.0 + tmp2)));
        rcw(i, k, ns) = (((ccrain(i, k) * fac) * csca) * faq(i, k, ns));
        rcw(i, k, ns) = (rcw(i, k, ns) / fc);
        rcw(i, k, ns) = (-(tstep * rcw(i, k, ns)));
      } }
    } }
  } }
  exp_v((*cm_tmp(((jpdw * model_levels) * p_fieldda))), ptr(rcw), ptr(rcw_out));
  for (int _i24 = 1; _i24 <= jpdw; ++_i24)
    for (int _i23 = 1; _i23 <= model_levels; ++_i23)
      for (int _i22 = 1; _i22 <= p_fieldda; ++_i22)
        rcw(_i22, _i23, _i24) = ((1 - fc) + (fc * rcw_out(_i22, _i23, _i24)));
  log_v((*cm_tmp(((jpdw * model_levels) * p_fieldda))), ptr(rcw), ptr(rcw_out));
  { const int _e25 = jpdw;
  for (ns = 1; ns <= _e25; ++ns) {
    { const int _e26 = model_levels;
    for (k = 1; k <= _e26; ++k) {
      { const int _e27 = last_point;
      for (i = first_point; i <= _e27; ++i) {
        rwcon(i, k, ns) = (-(rcw_out(i, k, ns) / tstep));
      } }
    } }
  } }
  { const int _e28 = jpdw;
  for (ns = 1; ns <= _e28; ++ns) {
    { const int _e29 = model_levels;
    for (k = 1; k <= _e29; ++k) {
      { const int _e30 = last_point;
      for (i = first_point; i <= _e30; ++i) {
        rdw = (((ddrain(i, k) * fac) * dsca) * faq(i, k, ns));
        if (((lat(i) >= nlat) || (lat(i) <= slat))) {
          if ((t(i, k) >= tmax)) {
            flim = 1.0;
          } else if ((t(i, k) < tmin)) {
            flim = 0.0;
          } else {
            flim = (1.0 + (0.05 * ((t(i, k) - tmax))));
          }
          rdw = (rdw * flim);
        }
        rwdyn(i, k, ns) = rdw;
      } }
    } }
  } }
  { const int _e31 = jpdw;
  for (ns = 1; ns <= _e31; ++ns) {
    { const int _e32 = model_levels;
    for (k = 1; k <= _e32; ++k) {
      { const int _e33 = last_point;
      for (i = first_point; i <= _e33; ++i) {
        wetrt(i, k, ns) = (rwcon(i, k, ns) + rwdyn(i, k, ns));
      } }
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
