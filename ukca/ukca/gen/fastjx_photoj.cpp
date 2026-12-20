// fastjx_photoj (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/fastjx_photoj.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/fastjx_data.hpp"
#include "physics/ukca/gen/fastjx_sphere.hpp"
#include "physics/ukca/gen/fastjx_extral.hpp"
#include "physics/ukca/gen/fastjx_data.hpp"
#include "physics/ukca/gen/fastjx_opmie.hpp"
#include "physics/ukca/gen/fastjx_jratet.hpp"

namespace lfric::physics::uk {

// fastjx_photoj (fastjx_photoj.f90 lines 77-403)
void fastjx_photoj(V4<double> zpj_v) {
  using fastjx_data::amf2;
  using fastjx_data::atau;
  using fastjx_data::atau0;
  using fastjx_data::dm_3d;
  using fastjx_data::dm_block;
  using fastjx_data::fl;
  using fastjx_data::fl_cyc;
  using fastjx_data::jfacta;
  using fastjx_data::jind;
  using fastjx_data::jpcl;
  using fastjx_data::jppj;
  using fastjx_data::jtaumx;
  using fastjx_data::kpcx;
  using fastjx_data::lpar;
  using fastjx_data::miedx;
  using fastjx_data::mx;
  using fastjx_data::n_;
  using fastjx_data::njval;
  using fastjx_data::nsl;
  using fastjx_data::o3_3d;
  using fastjx_data::o3_block;
  using fastjx_data::od_block;
  using fastjx_data::od600;
  using fastjx_data::odi_3d;
  using fastjx_data::odi_block;
  using fastjx_data::ods_3d;
  using fastjx_data::ods_block;
  using fastjx_data::odw_3d;
  using fastjx_data::odw_block;
  using fastjx_data::paa;
  using fastjx_data::pz_all;
  using fastjx_data::pz_block;
  using fastjx_data::qaa;
  using fastjx_data::qo2;
  using fastjx_data::qo3;
  using fastjx_data::qrayl;
  using fastjx_data::rz_all;
  using fastjx_data::rz_block;
  using fastjx_data::sa_block;
  using fastjx_data::saa;
  using fastjx_data::sw_band_aer;
  using fastjx_data::sw_phases;
  using fastjx_data::szafac;
  using fastjx_data::tqq;
  using fastjx_data::tz_3d;
  using fastjx_data::tz_block;
  using fastjx_data::u0;
  using fastjx_data::w_;
  using fastjx_data::wl;
  V4<double> zpj = rebase(zpj_v, 1, 1, 1, 1);
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "FASTJX_PHOTOJ";
  [[maybe_unused]] A1<int> jxtra(1, ((lpar * 2) + 3));
  [[maybe_unused]] double wave = uninit_value<double>();
  [[maybe_unused]] double ttt = uninit_value<double>();
  [[maybe_unused]] double xqo2 = uninit_value<double>();
  [[maybe_unused]] double xqo3 = uninit_value<double>();
  [[maybe_unused]] double odabs = uninit_value<double>();
  [[maybe_unused]] double odray = uninit_value<double>();
  [[maybe_unused]] A2<double> dtaux(1, ((lpar + 1)), 1, w_);
  [[maybe_unused]] A2<double> flxd(1, ((lpar + 1)), 1, w_);
  [[maybe_unused]] A3<double> pomegax(1, sw_phases, 1, ((lpar + 1)), 1, w_);
  [[maybe_unused]] A2<double> ssa(1, sw_band_aer, 1, ((lpar + 1)));
  [[maybe_unused]] A3<double> sleg(1, sw_phases, 1, sw_band_aer, 1, ((lpar + 1)));
  [[maybe_unused]] A2<double> fjact(1, lpar, 1, w_);
  [[maybe_unused]] A1<double> fjtop(1, w_);
  [[maybe_unused]] A1<double> fjbot(1, w_);
  [[maybe_unused]] A1<double> fsbot(1, w_);
  [[maybe_unused]] A2<double> fjflx(1, lpar, 1, w_);
  [[maybe_unused]] A1<double> flxd0(1, w_);
  [[maybe_unused]] A2<double> fff(1, w_, 1, jpcl);
  static double solf = 1.0;
  [[maybe_unused]] A2<double> valjl(1, jpcl, 1, njval);
  [[maybe_unused]] A2<double> qxmie(1, sw_band_aer, 1, mx);
  [[maybe_unused]] A1<double> rfl(1, w_);
  [[maybe_unused]] A2<double> zj(1, jpcl, 1, jppj);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ix = uninit_value<int>();
  [[maybe_unused]] int kmie = uninit_value<int>();
  [[maybe_unused]] A1<double> o3_ix(1, (lpar + 1));
  [[maybe_unused]] A1<double> dm_ix(1, (lpar + 1));
  [[maybe_unused]] A1<double> tz_ix(1, (lpar + 1));
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i2 = 1; _i2 <= jppj; ++_i2)
    for (int _i1 = 1; _i1 <= jpcl; ++_i1)
      zj(_i1, _i2) = 0.0;
  { const int _e3 = ((lpar + 1));
  for (i = 1; i <= _e3; ++i) {
    { const int _e4 = kpcx;
    for (ix = 1; ix <= _e4; ++ix) {
      dm_block(ix, i) = dm_3d(nsl(1, ix), nsl(2, ix), i);
      o3_block(ix, i) = o3_3d(nsl(1, ix), nsl(2, ix), i);
      tz_block(ix, i) = tz_3d(nsl(1, ix), nsl(2, ix), i);
      odi_block(ix, i) = odi_3d(nsl(1, ix), nsl(2, ix), i);
      odw_block(ix, i) = odw_3d(nsl(1, ix), nsl(2, ix), i);
      ods_block(ix, i) = ods_3d(nsl(1, ix), nsl(2, ix), i);
      pz_block(ix, i) = pz_all(nsl(1, ix), nsl(2, ix), i);
      rz_block(ix, i) = rz_all(nsl(1, ix), nsl(2, ix), i);
      if ((i == ((lpar + 1)))) {
        pz_block(ix, ((lpar + 2))) = pz_all(nsl(1, ix), nsl(2, ix), ((lpar + 2)));
        rz_block(ix, ((lpar + 2))) = rz_all(nsl(1, ix), nsl(2, ix), ((lpar + 2)));
      }
    } }
  } }
  { const int _e5 = kpcx;
  for (ix = 1; ix <= _e5; ++ix) {
    for (int _i6 = 1; _i6 <= (lpar + 1); ++_i6)
      o3_ix(_i6) = o3_block(ix, (_i6 - (1) + (o3_block.lb(2))));
    for (int _i7 = 1; _i7 <= (lpar + 1); ++_i7)
      dm_ix(_i7) = dm_block(ix, (_i7 - (1) + (dm_block.lb(2))));
    for (int _i8 = 1; _i8 <= (lpar + 1); ++_i8)
      tz_ix(_i8) = tz_block(ix, (_i8 - (1) + (tz_block.lb(2))));
    {
      const int _c1l1 = rz_block.lb(2);
      const int _c1n1 = fext(_c1l1, rz_block.ub(2));
      A1<double> _c1(1, _c1n1);
      for (int _c1k1 = 0; _c1k1 < _c1n1; ++_c1k1) _c1(_c1k1 + 1) = rz_block(ix, _c1l1 + _c1k1);  // copy-in
      fastjx_sphere(u0(ix), _c1.v.data(), &amf2(amf2.lb(1), amf2.lb(2), ix), ((lpar + 1)));
    }
    for (int _i11 = 1; _i11 <= w_; ++_i11)
      for (int _i10 = 1; _i10 <= ((lpar + 1)); ++_i10)
        for (int _i9 = 1; _i9 <= sw_phases; ++_i9)
          pomegax(_i9, _i10, _i11) = 0.0;
    for (int _i13 = 1; _i13 <= ((lpar + 1)); ++_i13)
      for (int _i12 = 1; _i12 <= sw_band_aer; ++_i12)
        ssa(_i12, _i13) = 0.0;
    for (int _i16 = 1; _i16 <= ((lpar + 1)); ++_i16)
      for (int _i15 = 1; _i15 <= sw_band_aer; ++_i15)
        for (int _i14 = 1; _i14 <= sw_phases; ++_i14)
          sleg(_i14, _i15, _i16) = 0.0;
    for (int _i18 = od_block.lb(3); _i18 <= od_block.ub(3); ++_i18)
      for (int _i17 = od_block.lb(2); _i17 <= od_block.ub(2); ++_i17)
        od_block(ix, _i17, _i18) = 0.0;
    for (int _i19 = od600.lb(2); _i19 <= od600.ub(2); ++_i19)
      od600(ix, _i19) = 0.0;
    { const int _e20 = sw_band_aer;
    for (j = 1; j <= _e20; ++j) {
      qxmie(j, 1) = ((qaa(j, miedx(1)) / qaa(4, miedx(1))));
      qxmie(j, 2) = ((qaa(j, miedx(2)) / qaa(4, miedx(2))));
      qxmie(j, 3) = ((qaa(j, miedx(3)) / qaa(4, miedx(3))));
      for (int _i21 = od_block.lb(3); _i21 <= od_block.ub(3); ++_i21)
        od_block(ix, j, _i21) = ((odw_block(ix, (_i21 - (od_block.lb(3)) + (odw_block.lb(2)))) * qxmie(j, 1)) + (odi_block(ix, (_i21 - (od_block.lb(3)) + (odi_block.lb(2)))) * qxmie(j, 2)));
      for (int _i22 = 1; _i22 <= ((lpar + 1)); ++_i22)
        ssa(j, _i22) = (((odw_block(ix, (_i22 - (1) + (odw_block.lb(2)))) * qxmie(j, 1)) * saa(j, miedx(1))) + ((odi_block(ix, (_i22 - (1) + (odi_block.lb(2)))) * qxmie(j, 2)) * saa(j, miedx(2))));
      { const int _e23 = sw_phases;
      for (k = 1; k <= _e23; ++k) {
        { const int _e24 = ((lpar + 1));
        for (l = 1; l <= _e24; ++l) {
          sleg(k, j, l) = ((((odw_block(ix, l) * qxmie(j, 1)) * saa(j, miedx(1))) * paa(k, j, miedx(1))) + (((odi_block(ix, l) * qxmie(j, 2)) * saa(j, miedx(2))) * paa(k, j, miedx(2))));
        } }
      } }
    } }
    for (int _i25 = od600.lb(2); _i25 <= od600.ub(2); ++_i25)
      od600(ix, _i25) = od_block(ix, 4, (_i25 - (od600.lb(2)) + (od_block.lb(3))));
    {
      const int _c2l1 = od600.lb(2);
      const int _c2n1 = fext(_c2l1, od600.ub(2));
      A1<double> _c2(1, _c2n1);
      for (int _c2k1 = 0; _c2k1 < _c2n1; ++_c2k1) _c2(_c2k1 + 1) = od600(ix, _c2l1 + _c2k1);  // copy-in
      fastjx_extral(_c2.v.data(), ((lpar + 1)), (((2 * lpar) + 2)), n_, jtaumx, atau, atau0, ptr(jxtra));
    }
    { const int _e26 = sw_band_aer;
    for (j = 1; j <= _e26; ++j) {
      for (int _i27 = od_block.lb(3); _i27 <= od_block.ub(3); ++_i27)
        od_block(ix, j, _i27) = (od_block(ix, j, _i27) + (ods_block(ix, (_i27 - (od_block.lb(3)) + (ods_block.lb(2)))) * qxmie(j, 3)));
      for (int _i28 = 1; _i28 <= ((lpar + 1)); ++_i28)
        ssa(j, _i28) = (ssa(j, _i28) + ((ods_block(ix, (_i28 - (1) + (ods_block.lb(2)))) * qxmie(j, 3)) * saa(j, miedx(3))));
      { const int _e29 = sw_phases;
      for (k = 1; k <= _e29; ++k) {
        { const int _e30 = ((lpar + 1));
        for (l = 1; l <= _e30; ++l) {
          sleg(k, j, l) = (sleg(k, j, l) + (((ods_block(ix, l) * qxmie(j, 3)) * saa(j, miedx(3))) * paa(k, j, miedx(3))));
        } }
      } }
      { const int _e31 = ((lpar + 1));
      for (l = 1; l <= _e31; ++l) {
        if ((od_block(ix, j, l) > 0.0)) {
          ssa(j, l) = (ssa(j, l) / od_block(ix, j, l));
          { const int _e32 = sw_phases;
          for (k = 1; k <= _e32; ++k) {
            sleg(k, j, l) = (sleg(k, j, l) / od_block(ix, j, l));
          } }
        }
      } }
    } }
    { const int _e33 = w_;
    for (k = 1; k <= _e33; ++k) {
      wave = wl(k);
      kmie = 1;
      if ((wave > 255.0e0)) kmie = 2;
      if ((wave > 355.0e0)) kmie = 3;
      if ((wave > 500.0e0)) kmie = 4;
      if ((wave > 800.0e0)) kmie = 5;
      { const int _e34 = ((lpar + 1));
      for (l = 1; l <= _e34; ++l) {
        ttt = tz_ix(l);
        xqo2 = flint(ttt, tqq(1, 1), tqq(2, 1), tqq(3, 1), qo2(k, 1), qo2(k, 2), qo2(k, 3));
        xqo3 = flint(ttt, tqq(1, 2), tqq(2, 2), tqq(3, 2), qo3(k, 1), qo3(k, 2), qo3(k, 3));
        odabs = ((xqo3 * o3_ix(l)) + ((xqo2 * dm_ix(l)) * 0.20948e0));
        odray = (dm_ix(l) * qrayl(k));
        dtaux(l, k) = ((od_block(ix, kmie, l) + odabs) + odray);
        { const int _e35 = sw_phases;
        for (i = 1; i <= _e35; ++i) {
          pomegax(i, l, k) = (sleg(i, kmie, l) * od_block(ix, kmie, l));
        } }
        pomegax(1, l, k) = (pomegax(1, l, k) + (1.0e0 * odray));
        pomegax(3, l, k) = (pomegax(3, l, k) + (0.5e0 * odray));
        { const int _e36 = sw_phases;
        for (i = 1; i <= _e36; ++i) {
          pomegax(i, l, k) = (pomegax(i, l, k) / dtaux(l, k));
        } }
      } }
    } }
    for (int _i37 = 1; _i37 <= w_; ++_i37)
      rfl(_i37) = sa_block(ix);
    fastjx_opmie(ptr(dtaux), ptr(pomegax), u0(ix), ptr(rfl), &amf2(amf2.lb(1), amf2.lb(2), ix), ptr(jxtra), ptr(fjact), ptr(fjtop), ptr(fjbot), ptr(fsbot), ptr(fjflx), ptr(flxd), ptr(flxd0));
    { const int _e38 = w_;
    for (k = 1; k <= _e38; ++k) {
      { const int _e39 = jpcl;
      for (l = 1; l <= _e39; ++l) {
        fff(k, l) = ((solf * ((fl(k) + fl_cyc(k)))) * fjact(l, k));
      } }
    } }
    {
      const int _c3l1 = pz_block.lb(2);
      const int _c3n1 = fext(_c3l1, pz_block.ub(2));
      A1<double> _c3(1, _c3n1);
      for (int _c3k1 = 0; _c3k1 < _c3n1; ++_c3k1) _c3(_c3k1 + 1) = pz_block(ix, _c3l1 + _c3k1);  // copy-in
      const int _c4l1 = tz_block.lb(2);
      const int _c4n1 = fext(_c4l1, tz_block.ub(2));
      A1<double> _c4(1, _c4n1);
      for (int _c4k1 = 0; _c4k1 < _c4n1; ++_c4k1) _c4(_c4k1 + 1) = tz_block(ix, _c4l1 + _c4k1);  // copy-in
      fastjx_jratet(_c3.v.data(), _c4.v.data(), ptr(fff), ptr(valjl));
    }
    { const int _e40 = jpcl;
    for (l = 1; l <= _e40; ++l) {
      { const int _e41 = jppj;
      for (j = 1; j <= _e41; ++j) {
        if ((jind(j) > 0)) {
          zj(l, j) = (valjl(l, jind(j)) * jfacta(j));
        } else {
          zj(l, j) = 0.0e0;
        }
        zpj(nsl(1, ix), nsl(2, ix), l, j) = (zj(l, j) * szafac(ix));
      } }
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
