// ukca_water_content_v (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_water_content_v.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"

namespace lfric::physics::uk {

// ukca_water_content_v (ukca_water_content_v.f90 lines 54-347)
void ukca_water_content_v(int nv, lg* mask_p, double* cl_p, double* rh_p, lg* ions_p, double* wc_p) {
  using ukca_mode_setup::ncation;
  using ukca_mode_setup::nanion;
  using ukca_config_specification_mod::glomap_config;
  V1<lg> mask{mask_p, 1};
  V2<double> cl{cl_p, 1, (nv), (-nanion), (ncation) - ((-nanion)) + 1};
  V1<double> rh{rh_p, 1};
  V2<lg> ions{ions_p, 1, (nv), (-nanion), (ncation) - ((-nanion)) + 1};
  V1<double> wc{wc_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_WATER_CONTENT_V";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ia = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] A1<int> idx(1, nv);
  [[maybe_unused]] A1<double> aw(1, nv);
  [[maybe_unused]] A1<double> dum(1, nv);
  [[maybe_unused]] A2<double> cli(1, nv, (-nanion), ncation);
  [[maybe_unused]] A3<double> clp(1, nv, 1, ncation, (-nanion), (-1));
  [[maybe_unused]] A3<double> mb(1, nv, 1, ncation, (-nanion), (-1));
  [[maybe_unused]] A1<double> n((-nanion), ncation);
  static thread_local A1<double> z((-nanion), ncation, double());
  static thread_local A3<double> y(1, 3, (-4), (-1), 0, 7, double());
  static thread_local A2<double> rh_min(1, 3, (-4), (-1), double());
  static thread_local A2<double> molal_max(1, 3, (-4), (-1), double());
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  static thread_local const bool _data0 = [&]() {
    static const double _v[] = {1.0, 1.0, 2.0, 1.0, 0.0, 1.0, 1.0, 1.0};
    std::size_t _p = 0;
    for (int i = (-nanion); (1) > 0 ? i <= ncation : i >= ncation; i += 1) {
    z(i) = static_cast<double>(_v[_p++]);
    }
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data0;
  static thread_local const bool _data1 = [&]() {
    static const double _v[] = {3.0391387536e1, (-1.8995058929e2), 9.7428231047e2, (-3.1680155761e3), 6.1400925314e3, (-6.9116348199e3), 4.1631475226e3, (-1.0383424491e3)};
    std::size_t _p = 0;
    for (int j = 0; (1) > 0 ? j <= 7 : j >= 7; j += 1) {
    y(1, (-1), j) = static_cast<double>(_v[_p++]);
    }
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data1;
  static thread_local const bool _data2 = [&]() {
    static const double _v[] = {0.0e0, 30.4e0};
    std::size_t _p = 0;
    rh_min(1, (-1)) = static_cast<double>(_v[_p++]);
    molal_max(1, (-1)) = static_cast<double>(_v[_p++]);
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data2;
  static thread_local const bool _data3 = [&]() {
    static const double _v[] = {3.0391387536e1, (-1.8995058929e2), 9.7428231047e2, (-3.1680155761e3), 6.1400925314e3, (-6.9116348199e3), 4.1631475226e3, (-1.0383424491e3)};
    std::size_t _p = 0;
    for (int j = 0; (1) > 0 ? j <= 7 : j >= 7; j += 1) {
    y(1, (-2), j) = static_cast<double>(_v[_p++]);
    }
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data3;
  static thread_local const bool _data4 = [&]() {
    static const double _v[] = {0.0e0, 30.4e0};
    std::size_t _p = 0;
    rh_min(1, (-2)) = static_cast<double>(_v[_p++]);
    molal_max(1, (-2)) = static_cast<double>(_v[_p++]);
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data4;
  static thread_local const bool _data5 = [&]() {
    static const double _v[] = {2.306844303e1, (-3.563608869e1), (-6.210577919e1), 5.510176187e2, (-1.460055286e3), 1.894467542e3, (-1.220611402e2), 3.098597737e2};
    std::size_t _p = 0;
    for (int j = 0; (1) > 0 ? j <= 7 : j >= 7; j += 1) {
    y(1, (-3), j) = static_cast<double>(_v[_p++]);
    }
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data5;
  static thread_local const bool _data6 = [&]() {
    static const double _v[] = {0.0e0, 22.6e0};
    std::size_t _p = 0;
    rh_min(1, (-3)) = static_cast<double>(_v[_p++]);
    molal_max(1, (-3)) = static_cast<double>(_v[_p++]);
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data6;
  static thread_local const bool _data7 = [&]() {
    static const double _v[] = {1.874637647e1, (-2.052465972e1), (-9.485082073e1), 5.362930715e2, (-1.223331346e3), 1.427089861e3, (-8.344219112e2), 1.90992437e2};
    std::size_t _p = 0;
    for (int j = 0; (1) > 0 ? j <= 7 : j >= 7; j += 1) {
    y(1, (-4), j) = static_cast<double>(_v[_p++]);
    }
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data7;
  static thread_local const bool _data8 = [&]() {
    static const double _v[] = {0.0e0, 18.5e0};
    std::size_t _p = 0;
    rh_min(1, (-4)) = static_cast<double>(_v[_p++]);
    molal_max(1, (-4)) = static_cast<double>(_v[_p++]);
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data8;
  static thread_local const bool _data9 = [&]() {
    static const double _v[] = {1.8457001681e2, (-1.6147765817e3), 8.444076586e3, (-2.6813441936e4), 5.0821277356e4, (-5.5964847603e4), 3.2945298603e4, (-8.002609678e3)};
    std::size_t _p = 0;
    for (int j = 0; (1) > 0 ? j <= 7 : j >= 7; j += 1) {
    y(2, (-1), j) = static_cast<double>(_v[_p++]);
    }
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data9;
  static thread_local const bool _data10 = [&]() {
    static const double _v[] = {1.9e0, 158.0e0};
    std::size_t _p = 0;
    rh_min(2, (-1)) = static_cast<double>(_v[_p++]);
    molal_max(2, (-1)) = static_cast<double>(_v[_p++]);
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data10;
  static thread_local const bool _data11 = [&]() {
    static const double _v[] = {5.5983158e2, (-2.56942664e3), 4.47450201e3, (-3.45021842e3), 9.8527913e2, 0.0e0, 0.0e0, 0.0e0};
    std::size_t _p = 0;
    for (int j = 0; (1) > 0 ? j <= 7 : j >= 7; j += 1) {
    y(2, (-2), j) = static_cast<double>(_v[_p++]);
    }
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data11;
  static thread_local const bool _data12 = [&]() {
    static const double _v[] = {58.0e0, 13.1e0};
    std::size_t _p = 0;
    rh_min(2, (-2)) = static_cast<double>(_v[_p++]);
    molal_max(2, (-2)) = static_cast<double>(_v[_p++]);
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data12;
  static thread_local const bool _data13 = [&]() {
    static const double _v[] = {3.10221762e2, (-1.82975944e3), 5.13445395e3, (-8.01200018e3), 7.07630664e3, (-3.33365806e3), 6.5442029e2, 0.0e0};
    std::size_t _p = 0;
    for (int j = 0; (1) > 0 ? j <= 7 : j >= 7; j += 1) {
    y(2, (-3), j) = static_cast<double>(_v[_p++]);
    }
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data13;
  static thread_local const bool _data14 = [&]() {
    static const double _v[] = {30.0e0, 56.8e0};
    std::size_t _p = 0;
    rh_min(2, (-3)) = static_cast<double>(_v[_p++]);
    molal_max(2, (-3)) = static_cast<double>(_v[_p++]);
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data14;
  static thread_local const bool _data15 = [&]() {
    static const double _v[] = {5.875248e1, (-1.8781997e2), 2.7211377e2, (-1.8458287e2), 4.153689e1, 0.0e0, 0.0e0, 0.0e0};
    std::size_t _p = 0;
    for (int j = 0; (1) > 0 ? j <= 7 : j >= 7; j += 1) {
    y(2, (-4), j) = static_cast<double>(_v[_p++]);
    }
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data15;
  static thread_local const bool _data16 = [&]() {
    static const double _v[] = {47.0e0, 13.5e0};
    std::size_t _p = 0;
    rh_min(2, (-4)) = static_cast<double>(_v[_p++]);
    molal_max(2, (-4)) = static_cast<double>(_v[_p++]);
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data16;
  static thread_local const bool _data17 = [&]() {
    static const double _v[] = {2.9997156464e2, (-2.8936374637e3), 1.4959985537e4, (-4.5185935292e4), 8.110895603e4, (-8.4994863218e4), 4.7928255412e4, (-1.1223105556e4)};
    std::size_t _p = 0;
    for (int j = 0; (1) > 0 ? j <= 7 : j >= 7; j += 1) {
    y(3, (-1), j) = static_cast<double>(_v[_p++]);
    }
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data17;
  static thread_local const bool _data18 = [&]() {
    static const double _v[] = {6.5e0, 165.0e0};
    std::size_t _p = 0;
    rh_min(3, (-1)) = static_cast<double>(_v[_p++]);
    molal_max(3, (-1)) = static_cast<double>(_v[_p++]);
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data18;
  static thread_local const bool _data19 = [&]() {
    static const double _v[] = {1.1065495e2, (-3.6759197e2), 5.0462934e2, (-3.1543839e2), 6.770824e1, 0.0e0, 0.0e0, 0.0e0};
    std::size_t _p = 0;
    for (int j = 0; (1) > 0 ? j <= 7 : j >= 7; j += 1) {
    y(3, (-2), j) = static_cast<double>(_v[_p++]);
    }
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data19;
  static thread_local const bool _data20 = [&]() {
    static const double _v[] = {37.0e0, 29.0e0};
    std::size_t _p = 0;
    rh_min(3, (-2)) = static_cast<double>(_v[_p++]);
    molal_max(3, (-2)) = static_cast<double>(_v[_p++]);
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data20;
  static thread_local const bool _data21 = [&]() {
    static const double _v[] = {3.983916445e3, 1.153123266e4, (-2.13956707e5), 7.926990533e5, (-1.407853405e6), 1.351250086e6, (-6.770046795e5), 1.393507324e5};
    std::size_t _p = 0;
    for (int j = 0; (1) > 0 ? j <= 7 : j >= 7; j += 1) {
    y(3, (-3), j) = static_cast<double>(_v[_p++]);
    }
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data21;
  static thread_local const bool _data22 = [&]() {
    static const double _v[] = {62.0e0, 28.0e0};
    std::size_t _p = 0;
    rh_min(3, (-3)) = static_cast<double>(_v[_p++]);
    molal_max(3, (-3)) = static_cast<double>(_v[_p++]);
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data22;
  static thread_local const bool _data23 = [&]() {
    static const double _v[] = {(-7.110541604e3), 7.217772665e4, (-3.071054075e5), 7.144764216e5, (-9.840230371e5), 8.03407288e5, (-3.603924022e5), 6.856992393e4};
    std::size_t _p = 0;
    for (int j = 0; (1) > 0 ? j <= 7 : j >= 7; j += 1) {
    y(3, (-4), j) = static_cast<double>(_v[_p++]);
    }
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data23;
  static thread_local const bool _data24 = [&]() {
    static const double _v[] = {47.0e0, 23.2e0};
    std::size_t _p = 0;
    rh_min(3, (-4)) = static_cast<double>(_v[_p++]);
    molal_max(3, (-4)) = static_cast<double>(_v[_p++]);
    if (_p != std::size(_v)) throw std::runtime_error("ukca_water_content_v: DATA value count");
    return true;
  }();
  (void)_data24;
  if (glomap_config.l_fix_ukca_water_content) y(1, (-3), 6) = (-1.220611402e3);
  m = 0;
  { const int _e1 = nv;
  for (i = 1; i <= _e1; ++i) {
    if (mask(i)) {
      m = (m + 1);
      idx(m) = i;
    }
  } }
  { const int _e2 = ncation;
  for (i = (-nanion); i <= _e2; ++i) {
    for (int _i3 = 1; _i3 <= m; ++_i3)
      cli(_i3, i) = cl(idx(_i3), i);
  } }
  { const int _e4 = ncation;
  for (ic = 1; ic <= _e4; ++ic) {
    { const int _e5 = (-1);
    for (ia = (-nanion); ia <= _e5; ++ia) {
      n(ic) = z(ia);
      n(ia) = z(ic);
      if (((std::abs((z(ic) - z(ia))) < std::numeric_limits<double>::epsilon()) && (std::abs((z(ia) - 1.0)) > std::numeric_limits<double>::epsilon()))) {
        n(ic) = (n(ic) / z(ic));
        n(ia) = (n(ia) / z(ia));
      }
      for (int _i6 = 1; _i6 <= m; ++_i6)
        if (((ions(idx(_i6), ia) && ions(idx(_i6), ic)))) clp(_i6, ic, ia) = fmin2((cli(_i6, ic) / n(ic)), (cli(_i6, ia) / n(ia)));
      for (int _i7 = 1; _i7 <= m; ++_i7)
        if (((ions(idx(_i7), ia) && ions(idx(_i7), ic)))) cli(_i7, ic) = (cli(_i7, ic) - (n(ic) * clp(_i7, ic, ia)));
      for (int _i8 = 1; _i8 <= m; ++_i8)
        if (((ions(idx(_i8), ia) && ions(idx(_i8), ic)))) cli(_i8, ia) = (cli(_i8, ia) - (n(ia) * clp(_i8, ic, ia)));
    } }
  } }
  if (glomap_config.l_fix_ukca_water_content) {
    { const int _e9 = ncation;
    for (ic = 1; ic <= _e9; ++ic) {
      { const int _e10 = (-1);
      for (ia = (-nanion); ia <= _e10; ++ia) {
        for (int _i11 = 1; _i11 <= m; ++_i11)
          aw(_i11) = rh(idx(_i11));
        std::vector<char> _mask12(std::size_t(((m) - (1) + 1)));
        for (int _i13 = 1; _i13 <= m; ++_i13)
          _mask12[std::size_t((_i13 - (1)))] = ((aw(_i13) < (rh_min(ic, ia) / 1.0e2)));
        for (int _i14 = 1; _i14 <= m; ++_i14)
          if (_mask12[std::size_t((_i14 - (1)))]) aw(_i14) = (rh_min(ic, ia) / 1.0e2);
        for (int _i15 = 1; _i15 <= m; ++_i15)
          mb(_i15, ic, ia) = 0.0;
        for (int _i16 = 1; _i16 <= m; ++_i16)
          if (((ions(idx(_i16), ia) && ions(idx(_i16), ic)))) mb(_i16, ic, ia) = (mb(_i16, ic, ia) + (y(ic, ia, 0) * fipow(aw(_i16), 0)));
        for (int _i17 = 1; _i17 <= m; ++_i17)
          if (((ions(idx(_i17), ia) && ions(idx(_i17), ic)))) mb(_i17, ic, ia) = (mb(_i17, ic, ia) + (y(ic, ia, 1) * fipow(aw(_i17), 1)));
        for (int _i18 = 1; _i18 <= m; ++_i18)
          if (((ions(idx(_i18), ia) && ions(idx(_i18), ic)))) mb(_i18, ic, ia) = (mb(_i18, ic, ia) + (y(ic, ia, 2) * fipow(aw(_i18), 2)));
        for (int _i19 = 1; _i19 <= m; ++_i19)
          if (((ions(idx(_i19), ia) && ions(idx(_i19), ic)))) mb(_i19, ic, ia) = (mb(_i19, ic, ia) + (y(ic, ia, 3) * fipow(aw(_i19), 3)));
        for (int _i20 = 1; _i20 <= m; ++_i20)
          if (((ions(idx(_i20), ia) && ions(idx(_i20), ic)))) mb(_i20, ic, ia) = (mb(_i20, ic, ia) + (y(ic, ia, 4) * fipow(aw(_i20), 4)));
        for (int _i21 = 1; _i21 <= m; ++_i21)
          if (((ions(idx(_i21), ia) && ions(idx(_i21), ic)))) mb(_i21, ic, ia) = (mb(_i21, ic, ia) + (y(ic, ia, 5) * fipow(aw(_i21), 5)));
        for (int _i22 = 1; _i22 <= m; ++_i22)
          if (((ions(idx(_i22), ia) && ions(idx(_i22), ic)))) mb(_i22, ic, ia) = (mb(_i22, ic, ia) + (y(ic, ia, 6) * fipow(aw(_i22), 6)));
        for (int _i23 = 1; _i23 <= m; ++_i23)
          if (((ions(idx(_i23), ia) && ions(idx(_i23), ic)))) mb(_i23, ic, ia) = (mb(_i23, ic, ia) + (y(ic, ia, 7) * fipow(aw(_i23), 7)));
        for (int _i24 = 1; _i24 <= m; ++_i24)
          if (((ions(idx(_i24), ia) && ions(idx(_i24), ic)))) mb(_i24, ic, ia) = fmin2(mb(_i24, ic, ia), molal_max(ic, ia));
      } }
    } }
  } else {
    for (int _i9 = 1; _i9 <= m; ++_i9)
      aw(_i9) = rh(idx(_i9));
    { const int _e10 = ncation;
    for (ic = 1; ic <= _e10; ++ic) {
      { const int _e11 = (-1);
      for (ia = (-nanion); ia <= _e11; ++ia) {
        std::vector<char> _mask12(std::size_t(((m) - (1) + 1)));
        for (int _i13 = 1; _i13 <= m; ++_i13)
          _mask12[std::size_t((_i13 - (1)))] = ((aw(_i13) < (rh_min(ic, ia) / 1.0e2)));
        for (int _i14 = 1; _i14 <= m; ++_i14)
          if (_mask12[std::size_t((_i14 - (1)))]) aw(_i14) = (rh_min(ic, ia) / 1.0e2);
        for (int _i15 = 1; _i15 <= m; ++_i15)
          mb(_i15, ic, ia) = 0.0;
        for (int _i16 = 1; _i16 <= m; ++_i16)
          if (((ions(idx(_i16), ia) && ions(idx(_i16), ic)))) mb(_i16, ic, ia) = (mb(_i16, ic, ia) + (y(ic, ia, 0) * fipow(aw(_i16), 0)));
        for (int _i17 = 1; _i17 <= m; ++_i17)
          if (((ions(idx(_i17), ia) && ions(idx(_i17), ic)))) mb(_i17, ic, ia) = (mb(_i17, ic, ia) + (y(ic, ia, 1) * fipow(aw(_i17), 1)));
        for (int _i18 = 1; _i18 <= m; ++_i18)
          if (((ions(idx(_i18), ia) && ions(idx(_i18), ic)))) mb(_i18, ic, ia) = (mb(_i18, ic, ia) + (y(ic, ia, 2) * fipow(aw(_i18), 2)));
        for (int _i19 = 1; _i19 <= m; ++_i19)
          if (((ions(idx(_i19), ia) && ions(idx(_i19), ic)))) mb(_i19, ic, ia) = (mb(_i19, ic, ia) + (y(ic, ia, 3) * fipow(aw(_i19), 3)));
        for (int _i20 = 1; _i20 <= m; ++_i20)
          if (((ions(idx(_i20), ia) && ions(idx(_i20), ic)))) mb(_i20, ic, ia) = (mb(_i20, ic, ia) + (y(ic, ia, 4) * fipow(aw(_i20), 4)));
        for (int _i21 = 1; _i21 <= m; ++_i21)
          if (((ions(idx(_i21), ia) && ions(idx(_i21), ic)))) mb(_i21, ic, ia) = (mb(_i21, ic, ia) + (y(ic, ia, 5) * fipow(aw(_i21), 5)));
        for (int _i22 = 1; _i22 <= m; ++_i22)
          if (((ions(idx(_i22), ia) && ions(idx(_i22), ic)))) mb(_i22, ic, ia) = (mb(_i22, ic, ia) + (y(ic, ia, 6) * fipow(aw(_i22), 6)));
        for (int _i23 = 1; _i23 <= m; ++_i23)
          if (((ions(idx(_i23), ia) && ions(idx(_i23), ic)))) mb(_i23, ic, ia) = (mb(_i23, ic, ia) + (y(ic, ia, 7) * fipow(aw(_i23), 7)));
        for (int _i24 = 1; _i24 <= m; ++_i24)
          if (((ions(idx(_i24), ia) && ions(idx(_i24), ic)))) mb(_i24, ic, ia) = fmin2(mb(_i24, ic, ia), molal_max(ic, ia));
      } }
    } }
  }
  for (int _i25 = 1; _i25 <= m; ++_i25)
    dum(_i25) = 0.0;
  { const int _e26 = ncation;
  for (ic = 1; ic <= _e26; ++ic) {
    { const int _e27 = (-1);
    for (ia = (-nanion); ia <= _e27; ++ia) {
      for (int _i28 = 1; _i28 <= m; ++_i28)
        if (((ions(idx(_i28), ia) && ions(idx(_i28), ic)))) dum(_i28) = (dum(_i28) + (clp(_i28, ic, ia) / mb(_i28, ic, ia)));
    } }
  } }
  for (int _i = 1; _i <= m; ++_i) wc(idx(_i)) = ((1.0 / 18.0e-3)) * dum(_i);  // hand
  return;
}

}  // namespace lfric::physics::uk
