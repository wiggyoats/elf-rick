// ukca_fdiss (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_fdiss.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"

namespace lfric::physics::uk {

// ukca_fdiss (ukca_fdiss.f90 lines 43-140)
void ukca_fdiss(int n_points, double qcl_min, double* t_p, double* p_p, double* qcl_p, double* fdiss_p, double* h_plus_1d_arr_p) {
  using asad_mod::ddhr;
  using asad_mod::dhr;
  using asad_mod::kd298;
  using asad_mod::k298;
  using asad_mod::jpeq;
  using asad_mod::jpdw;
  using ukca_constants::m_air;
  using ukca_config_constants_mod::rmol;
  V1<double> t{t_p, 1};
  V1<double> p{p_p, 1};
  V1<double> qcl{qcl_p, 1};
  V3<double> fdiss{fdiss_p, 1, (n_points), 1, (jpdw), 1, ((jpeq + 1))};
  V1<double> h_plus_1d_arr{h_plus_1d_arr_p, 1};
  const double p0 = 1.0135e5;
  const double inv_298 = (1.0 / 298.0);
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_FDISS";
  [[maybe_unused]] int ns = uninit_value<int>();
  [[maybe_unused]] A1<double> tmp1(1, n_points);
  [[maybe_unused]] A1<double> tmp2(1, n_points);
  [[maybe_unused]] A1<double> henry(1, n_points);
  [[maybe_unused]] A1<double> henry_eff(1, n_points);
  [[maybe_unused]] A1<double> qcla(1, n_points);
  [[maybe_unused]] A1<lg> todo(1, n_points);
  [[maybe_unused]] A2<double> eq_con(1, n_points, 1, jpeq);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i3 = 1; _i3 <= (jpeq + 1); ++_i3)
    for (int _i2 = 1; _i2 <= jpdw; ++_i2)
      for (int _i1 = 1; _i1 <= n_points; ++_i1)
        fdiss(_i1, _i2, _i3) = 0.0;
  for (int _i4 = 1; _i4 <= n_points; ++_i4)
    todo(_i4) = false;
  for (int _i5 = 1; _i5 <= n_points; ++_i5)
    if (((qcl(_i5) > qcl_min))) todo(_i5) = true;
  for (int _i6 = 1; _i6 <= n_points; ++_i6)
    if (((qcl(_i6) > qcl_min))) qcla(_i6) = (((qcl(_i6) * m_air) * p(_i6)) / ((rmol * t(_i6))));
  for (int _i7 = 1; _i7 <= n_points; ++_i7)
    if (((qcl(_i7) > qcl_min))) tmp1(_i7) = (((1.0 / t(_i7))) - inv_298);
  for (int _i8 = 1; _i8 <= n_points; ++_i8)
    if (((qcl(_i8) > qcl_min))) tmp2(_i8) = ((rmol * qcla(_i8)) * t(_i8));
  { const int _e9 = jpdw;
  for (ns = 1; ns <= _e9; ++ns) {
    if ((kd298(ns, 2) > 1e-12)) {
      for (int _i10 = 1; _i10 <= n_points; ++_i10)
        if ((todo(_i10))) henry(_i10) = (k298(ns) * std::exp((dhr(ns) * tmp1(_i10))));
      for (int _i11 = 1; _i11 <= n_points; ++_i11)
        if ((todo(_i11))) eq_con(_i11, 1) = (kd298(ns, 1) * std::exp((ddhr(ns, 1) * tmp1(_i11))));
      for (int _i12 = 1; _i12 <= n_points; ++_i12)
        if ((todo(_i12))) eq_con(_i12, 2) = (kd298(ns, 2) * std::exp((ddhr(ns, 2) * tmp1(_i12))));
      for (int _i13 = 1; _i13 <= n_points; ++_i13)
        if ((todo(_i13))) henry_eff(_i13) = (henry(_i13) * ((1.0 + (eq_con(_i13, 1) / h_plus_1d_arr(_i13)))));
      for (int _i14 = 1; _i14 <= n_points; ++_i14)
        if ((todo(_i14))) fdiss(_i14, ns, 1) = (1.0 / ((1.0 + ((p0 / ((tmp2(_i14) * henry(_i14))))))));
      for (int _i15 = 1; _i15 <= n_points; ++_i15)
        if ((todo(_i15))) fdiss(_i15, ns, 2) = (1.0 / ((1.0 + ((p0 / ((tmp2(_i15) * henry_eff(_i15))))))));
      for (int _i16 = 1; _i16 <= n_points; ++_i16)
        if ((todo(_i16))) fdiss(_i16, ns, 2) = (fdiss(_i16, ns, 2) - fdiss(_i16, ns, 1));
      for (int _i17 = 1; _i17 <= n_points; ++_i17)
        if ((todo(_i17))) henry_eff(_i17) = (henry(_i17) * (((1.0 + (eq_con(_i17, 1) / h_plus_1d_arr(_i17))) + ((eq_con(_i17, 1) * eq_con(_i17, 2)) / fipow(h_plus_1d_arr(_i17), 2)))));
      for (int _i18 = 1; _i18 <= n_points; ++_i18)
        if ((todo(_i18))) fdiss(_i18, ns, 3) = (1.0 / ((1.0 + ((p0 / ((tmp2(_i18) * henry_eff(_i18))))))));
      for (int _i19 = 1; _i19 <= n_points; ++_i19)
        if ((todo(_i19))) fdiss(_i19, ns, 3) = ((fdiss(_i19, ns, 3) - fdiss(_i19, ns, 2)) - fdiss(_i19, ns, 1));
    } else if ((kd298(ns, 1) > 1e-12)) {
      for (int _i20 = 1; _i20 <= n_points; ++_i20)
        if ((todo(_i20))) henry(_i20) = (k298(ns) * std::exp((dhr(ns) * tmp1(_i20))));
      for (int _i21 = 1; _i21 <= n_points; ++_i21)
        if ((todo(_i21))) eq_con(_i21, 1) = (kd298(ns, 1) * std::exp((ddhr(ns, 1) * tmp1(_i21))));
      for (int _i22 = 1; _i22 <= n_points; ++_i22)
        if ((todo(_i22))) henry_eff(_i22) = (henry(_i22) * ((1.0 + (eq_con(_i22, 1) / h_plus_1d_arr(_i22)))));
      for (int _i23 = 1; _i23 <= n_points; ++_i23)
        if ((todo(_i23))) tmp2(_i23) = ((rmol * qcla(_i23)) * t(_i23));
      for (int _i24 = 1; _i24 <= n_points; ++_i24)
        if ((todo(_i24))) fdiss(_i24, ns, 1) = (1.0 / ((1.0 + ((p0 / ((tmp2(_i24) * henry(_i24))))))));
      for (int _i25 = 1; _i25 <= n_points; ++_i25)
        if ((todo(_i25))) fdiss(_i25, ns, 2) = (1.0 / ((1.0 + ((p0 / ((tmp2(_i25) * henry_eff(_i25))))))));
      for (int _i26 = 1; _i26 <= n_points; ++_i26)
        if ((todo(_i26))) fdiss(_i26, ns, 2) = (fdiss(_i26, ns, 2) - fdiss(_i26, ns, 1));
    } else {
      if ((k298(ns) > 1e-12)) {
        for (int _i27 = 1; _i27 <= n_points; ++_i27)
          if ((todo(_i27))) henry(_i27) = (k298(ns) * std::exp((dhr(ns) * tmp1(_i27))));
        for (int _i28 = 1; _i28 <= n_points; ++_i28)
          if ((todo(_i28))) fdiss(_i28, ns, 1) = (1.0 / ((1.0 + ((p0 / ((tmp2(_i28) * henry(_i28))))))));
      }
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
