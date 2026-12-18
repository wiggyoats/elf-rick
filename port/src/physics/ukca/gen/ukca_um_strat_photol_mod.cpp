// ukca_um_strat_photol_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_um_strat_photol_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/photol_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_um_dissoc_mod.hpp"
#include "physics/ukca/gen/inijtab_mod.hpp"
#include "physics/ukca/gen/calcjs_mod.hpp"

namespace lfric::physics::uk {

// strat_photol (ukca_um_strat_photol_mod.f90 lines 64-688)
void strat_photol(int row_length, int rows, V2<std::string>& spj, double* pressure_p, double* temp_p, double* ozonecol_p, double* cos_zenith_angle_p, int* current_time_p, V3<double> photrates_v) {
  using photol_config_specification_mod::photol_config;
  using photol_config_specification_mod::i_scheme_fastjx;
  using photol_config_specification_mod::fjx_mode_2donly;
  using ukca_um_dissoc_mod::aj2a;
  using ukca_um_dissoc_mod::aj2b;
  using ukca_um_dissoc_mod::aj3;
  using ukca_um_dissoc_mod::aj3a;
  using ukca_um_dissoc_mod::ajbrcl;
  using ukca_um_dissoc_mod::ajbrno3;
  using ukca_um_dissoc_mod::ajbro;
  using ukca_um_dissoc_mod::ajc2oa;
  using ukca_um_dissoc_mod::ajc2ob;
  using ukca_um_dissoc_mod::ajccl4;
  using ukca_um_dissoc_mod::ajch3br;
  using ukca_um_dissoc_mod::ajch3cl;
  using ukca_um_dissoc_mod::ajch4;
  using ukca_um_dissoc_mod::ajchbr3;
  using ukca_um_dissoc_mod::ajcl2o2;
  using ukca_um_dissoc_mod::ajco2;
  using ukca_um_dissoc_mod::ajcof2;
  using ukca_um_dissoc_mod::ajcofcl;
  using ukca_um_dissoc_mod::ajcos;
  using ukca_um_dissoc_mod::ajcnita;
  using ukca_um_dissoc_mod::ajcnitb;
  using ukca_um_dissoc_mod::ajcs2;
  using ukca_um_dissoc_mod::ajdbrm;
  using ukca_um_dissoc_mod::ajf11;
  using ukca_um_dissoc_mod::ajf113;
  using ukca_um_dissoc_mod::ajf12;
  using ukca_um_dissoc_mod::ajf12b1;
  using ukca_um_dissoc_mod::ajf13b1;
  using ukca_um_dissoc_mod::ajf22;
  using ukca_um_dissoc_mod::ajh2o;
  using ukca_um_dissoc_mod::ajh2o2;
  using ukca_um_dissoc_mod::ajh2so4;
  using ukca_um_dissoc_mod::ajhcl;
  using ukca_um_dissoc_mod::ajhobr;
  using ukca_um_dissoc_mod::ajhocl;
  using ukca_um_dissoc_mod::ajhno3;
  using ukca_um_dissoc_mod::ajmcfm;
  using ukca_um_dissoc_mod::ajmhp;
  using ukca_um_dissoc_mod::ajn2o;
  using ukca_um_dissoc_mod::ajn2o5;
  using ukca_um_dissoc_mod::ajno;
  using ukca_um_dissoc_mod::ajno2;
  using ukca_um_dissoc_mod::ajno31;
  using ukca_um_dissoc_mod::ajno32;
  using ukca_um_dissoc_mod::ajoclo;
  using ukca_um_dissoc_mod::ajpna;
  using ukca_um_dissoc_mod::ajso3;
  V2<double> pressure{pressure_p, 1, (row_length), 1, (rows)};
  V2<double> temp{temp_p, 1, (row_length), 1, (rows)};
  V2<double> ozonecol{ozonecol_p, 1, (row_length), 1, (rows)};
  V2<double> cos_zenith_angle{cos_zenith_angle_p, 1, (row_length), 1, (rows)};
  V1<int> current_time{current_time_p, 1};
  V3<double> photrates = rebase(photrates_v, 1, 1, 1);
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "STRAT_PHOTOL";
  [[maybe_unused]] int theta_field_size = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int jppj = uninit_value<int>();
  [[maybe_unused]] double frac = uninit_value<double>();
  static lg firstcall = true;
  static lg tables_filled = false;
  static int current_month = 0;
  static int ih2o2 = 0;
  static int ihchoa = 0;
  static int ihchob = 0;
  static int iho2no2a = 0;
  static int ihno3 = 0;
  static int imeooh = 0;
  static int in2o5 = 0;
  static int ino2 = 0;
  static int ino3a = 0;
  static int ino3b = 0;
  static int io2a = 0;
  static int io2b = 0;
  static int io3a = 0;
  static int io3b = 0;
  static int io3sa = 0;
  static int io3sb = 0;
  static int ich4 = 0;
  static int ih2o = 0;
  static int ino = 0;
  static int in2o = 0;
  static int if11 = 0;
  static int if12 = 0;
  static int iclono2a = 0;
  static int iclono2b = 0;
  static int ihcl = 0;
  static int ihocl = 0;
  static int ioclo = 0;
  static int icl2o2 = 0;
  static int ibro = 0;
  static int ihobr = 0;
  static int ibrono2a = 0;
  static int ibrcl = 0;
  static int imebr = 0;
  static int iccl4 = 0;
  static int if113 = 0;
  static int imecl = 0;
  static int imcfm = 0;
  static int if22 = 0;
  static int ih1211 = 0;
  static int ih1301 = 0;
  static int icof2 = 0;
  static int icofcl = 0;
  static int ico2 = 0;
  static int ibrono2b = 0;
  static int iho2no2b = 0;
  static int icos = 0;
  static int idbrm = 0;
  static int ichbr3 = 0;
  static int ics2 = 0;
  static int ih2so4 = 0;
  static int iso3 = 0;
  [[maybe_unused]] int i_month = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  jppj = spj.size(1);
  i_month = current_time(2);
  if (firstcall) {
    { const int _e1 = jppj;
    for (k = 1; k <= _e1; ++k) {
      { const auto _c2 = spj(k, 1);
      if (fstreq(std::string(_c2), std::string("H2O2      "))) {
        ih2o2 = k;
      }
      else if (fstreq(std::string(_c2), std::string("HCHO      "))) {
        if ((((fstreq(std::string(spj(k, 3)), std::string("H2        ")))) || ((fstreq(std::string(spj(k, 4)), std::string("H2        ")))))) {
          ihchob = k;
        } else {
          ihchoa = k;
        }
      }
      else if (fstreq(std::string(_c2), std::string("HO2NO2    "))) {
        if ((((fstreq(std::string(spj(k, 3)), std::string("HO2       ")))) || ((fstreq(std::string(spj(k, 4)), std::string("HO2       ")))))) {
          iho2no2a = k;
        } else {
          iho2no2b = k;
        }
      }
      else if (fstreq(std::string(_c2), std::string("HONO2     "))) {
        ihno3 = k;
      }
      else if (fstreq(std::string(_c2), std::string("MeOOH     "))) {
        imeooh = k;
      }
      else if (fstreq(std::string(_c2), std::string("N2O5      "))) {
        in2o5 = k;
      }
      else if (fstreq(std::string(_c2), std::string("NO2       "))) {
        ino2 = k;
      }
      else if (fstreq(std::string(_c2), std::string("NO3       "))) {
        if ((((fstreq(std::string(spj(k, 3)), std::string("O(3P)     ")))) || ((fstreq(std::string(spj(k, 4)), std::string("O(3P)     ")))))) {
          ino3b = k;
        } else {
          ino3a = k;
        }
      }
      else if (fstreq(std::string(_c2), std::string("O2        "))) {
        if ((((fstreq(std::string(spj(k, 3)), std::string("O(1D)     ")))) || ((fstreq(std::string(spj(k, 4)), std::string("O(1D)     ")))))) {
          io2b = k;
        } else {
          io2a = k;
        }
      }
      else if (fstreq(std::string(_c2), std::string("O3        "))) {
        if ((((fstreq(std::string(spj(k, 3)), std::string("O(1D)     ")))) || ((fstreq(std::string(spj(k, 4)), std::string("O(1D)     ")))))) {
          io3a = k;
        } else {
          io3b = k;
        }
      }
      else if (fstreq(std::string(_c2), std::string("O3S       "))) {
        throw std::runtime_error("strat_photol: lines 273-280 not ported (not run in the BOMEX reference)");
      }
      else if (fstreq(std::string(_c2), std::string("CH4       "))) {
        ich4 = k;
      }
      else if (fstreq(std::string(_c2), std::string("H2O       ")) || fstreq(std::string(_c2), std::string("H2OS      "))) {
        ih2o = k;
      }
      else if (fstreq(std::string(_c2), std::string("NO        "))) {
        ino = k;
      }
      else if (fstreq(std::string(_c2), std::string("N2O       "))) {
        in2o = k;
      }
      else if (fstreq(std::string(_c2), std::string("CFCl3     "))) {
        if11 = k;
      }
      else if (fstreq(std::string(_c2), std::string("CF2Cl2    "))) {
        if12 = k;
      }
      else if (fstreq(std::string(_c2), std::string("ClONO2    "))) {
        if ((((fstreq(std::string(spj(k, 3)), std::string("Cl        ")))) || ((fstreq(std::string(spj(k, 4)), std::string("Cl        ")))))) {
          iclono2a = k;
        } else {
          iclono2b = k;
        }
      }
      else if (fstreq(std::string(_c2), std::string("HCl       "))) {
        ihcl = k;
      }
      else if (fstreq(std::string(_c2), std::string("HOCl      "))) {
        ihocl = k;
      }
      else if (fstreq(std::string(_c2), std::string("OClO      "))) {
        ioclo = k;
      }
      else if (fstreq(std::string(_c2), std::string("Cl2O2     "))) {
        icl2o2 = k;
      }
      else if (fstreq(std::string(_c2), std::string("BrO       "))) {
        ibro = k;
      }
      else if (fstreq(std::string(_c2), std::string("HOBr      "))) {
        ihobr = k;
      }
      else if (fstreq(std::string(_c2), std::string("BrONO2    "))) {
        if ((((fstreq(std::string(spj(k, 3)), std::string("Br        ")))) || ((fstreq(std::string(spj(k, 4)), std::string("Br        ")))))) {
          ibrono2a = k;
        } else {
          ibrono2b = k;
        }
      }
      else if (fstreq(std::string(_c2), std::string("BrCl      "))) {
        ibrcl = k;
      }
      else if (fstreq(std::string(_c2), std::string("MeBr      "))) {
        imebr = k;
      }
      else if (fstreq(std::string(_c2), std::string("CCl4      "))) {
        iccl4 = k;
      }
      else if (fstreq(std::string(_c2), std::string("CF2ClCFCl2"))) {
        if113 = k;
      }
      else if (fstreq(std::string(_c2), std::string("MeCl      "))) {
        imecl = k;
      }
      else if (fstreq(std::string(_c2), std::string("MeCCl3    "))) {
        imcfm = k;
      }
      else if (fstreq(std::string(_c2), std::string("CHF2Cl    "))) {
        if22 = k;
      }
      else if (fstreq(std::string(_c2), std::string("CF2ClBr   "))) {
        ih1211 = k;
      }
      else if (fstreq(std::string(_c2), std::string("CF3Br     "))) {
        ih1301 = k;
      }
      else if (fstreq(std::string(_c2), std::string("COF2      "))) {
        icof2 = k;
      }
      else if (fstreq(std::string(_c2), std::string("COFCl     "))) {
        icofcl = k;
      }
      else if (fstreq(std::string(_c2), std::string("CO2       "))) {
        ico2 = k;
      }
      else if (fstreq(std::string(_c2), std::string("COS       "))) {
        icos = k;
      }
      else if (fstreq(std::string(_c2), std::string("HONO      "))) {
      }
      else if (fstreq(std::string(_c2), std::string("MeONO2    "))) {
      }
      else if (fstreq(std::string(_c2), std::string("CHBr3     "))) {
        ichbr3 = k;
      }
      else if (fstreq(std::string(_c2), std::string("CH2Br2    "))) {
        idbrm = k;
      }
      else if (fstreq(std::string(_c2), std::string("CS2     "))) {
        ics2 = k;
      }
      else if (fstreq(std::string(_c2), std::string("H2SO4     "))) {
        ih2so4 = k;
      }
      else if (fstreq(std::string(_c2), std::string("SO3     "))) {
        iso3 = k;
      }
      }
    } }
    current_month = i_month;
    firstcall = false;
  }
  if ((tables_filled && ((current_month != i_month)))) {
    tables_filled = false;
    current_month = i_month;
  }
  if ((!tables_filled)) {
    inijtab(ptr(current_time), ((((photol_config.i_photol_scheme == i_scheme_fastjx)) && ((photol_config.fastjx_mode != fjx_mode_2donly)))));
    tables_filled = true;
  }
  theta_field_size = (row_length * rows);
  calcjs(1, theta_field_size, cos_zenith_angle_p, pressure_p, temp_p, ozonecol_p, theta_field_size);  // hand: 459
  { const int _e5 = rows;
  for (i = 1; i <= _e5; ++i) {
    { const int _e6 = row_length;
    for (j = 1; j <= _e6; ++j) {
      l = ((((i - 1)) * row_length) + j);
      if ((pressure(j, i) < 30000.0)) {
        if ((pressure(j, i) < 20000.0)) {
          frac = 1.0;
        } else {
          frac = (((30000.0 - pressure(j, i))) / 10000.0);
        }
        photrates(j, i, ih2o2) = ((frac * ajh2o2(l)) + (((1.0 - frac)) * photrates(j, i, ih2o2)));
        photrates(j, i, ihchob) = ((frac * ajc2ob(l)) + (((1.0 - frac)) * photrates(j, i, ihchob)));
        photrates(j, i, ihchoa) = ((frac * ajc2oa(l)) + (((1.0 - frac)) * photrates(j, i, ihchoa)));
        if ((iho2no2a > 0)) {
          if ((iho2no2b > 0)) {
            photrates(j, i, iho2no2a) = (((0.667 * frac) * ajpna(l)) + (((1.0 - frac)) * photrates(j, i, iho2no2a)));
            photrates(j, i, iho2no2b) = (((0.333 * frac) * ajpna(l)) + (((1.0 - frac)) * photrates(j, i, iho2no2b)));
          } else {
            photrates(j, i, iho2no2a) = ((frac * ajpna(l)) + (((1.0 - frac)) * photrates(j, i, iho2no2a)));
          }
        }
        photrates(j, i, ihno3) = ((frac * ajhno3(l)) + (((1.0 - frac)) * photrates(j, i, ihno3)));
        photrates(j, i, imeooh) = ((frac * ajmhp(l)) + (((1.0 - frac)) * photrates(j, i, imeooh)));
        photrates(j, i, in2o5) = ((frac * ajn2o5(l)) + (((1.0 - frac)) * photrates(j, i, in2o5)));
        photrates(j, i, ino2) = ((frac * ajno2(l)) + (((1.0 - frac)) * photrates(j, i, ino2)));
        photrates(j, i, ino3b) = ((frac * ajno32(l)) + (((1.0 - frac)) * photrates(j, i, ino3b)));
        photrates(j, i, ino3a) = ((frac * ajno31(l)) + (((1.0 - frac)) * photrates(j, i, ino3a)));
        photrates(j, i, io2a) = ((frac * aj2a(l)) + (((1.0 - frac)) * photrates(j, i, io2a)));
        photrates(j, i, io3a) = ((frac * aj3a(l)) + (((1.0 - frac)) * photrates(j, i, io3a)));
        photrates(j, i, io3b) = ((frac * aj3(l)) + (((1.0 - frac)) * photrates(j, i, io3b)));
        if ((io3sa > 0)) photrates(j, i, io3sa) = ((frac * aj3a(l)) + (((1.0 - frac)) * photrates(j, i, io3sa)));
        if ((io3sb > 0)) photrates(j, i, io3sb) = ((frac * aj3(l)) + (((1.0 - frac)) * photrates(j, i, io3sb)));
      }
      if ((io2b > 0)) {
        photrates(j, i, io2b) = aj2b(l);
      } else {
        photrates(j, i, io2a) = (photrates(j, i, io2a) + aj2b(l));
      }
      if ((ich4 > 0)) photrates(j, i, ich4) = ajch4(l);
      if ((ih2o > 0)) photrates(j, i, ih2o) = ajh2o(l);
      if ((ino > 0)) photrates(j, i, ino) = ajno(l);
      if ((in2o > 0)) photrates(j, i, in2o) = ajn2o(l);
      if ((if11 > 0)) photrates(j, i, if11) = ajf11(l);
      if ((if12 > 0)) photrates(j, i, if12) = ajf12(l);
      if ((iclono2a > 0)) {
        photrates(j, i, iclono2a) = ajcnita(l);
        if ((iclono2b == 0)) photrates(j, i, iclono2a) = (photrates(j, i, iclono2a) + ajcnitb(l));
      }
      if ((iclono2b > 0)) {
        photrates(j, i, iclono2b) = ajcnitb(l);
        if ((iclono2a == 0)) photrates(j, i, iclono2b) = (photrates(j, i, iclono2b) + ajcnita(l));
      }
      if ((ihcl > 0)) photrates(j, i, ihcl) = ajhcl(l);
      if ((ihocl > 0)) photrates(j, i, ihocl) = ajhocl(l);
      if ((ioclo > 0)) photrates(j, i, ioclo) = ajoclo(l);
      if ((icl2o2 > 0)) photrates(j, i, icl2o2) = ajcl2o2(l);
      if ((ibro > 0)) photrates(j, i, ibro) = ajbro(l);
      if ((ihobr > 0)) photrates(j, i, ihobr) = ajhobr(l);
      if (((ibrono2a * ibrono2b) > 0)) {
        photrates(j, i, ibrono2a) = (0.29 * ajbrno3(l));
        photrates(j, i, ibrono2b) = (0.71 * ajbrno3(l));
      } else if ((ibrono2a > 0)) {
        photrates(j, i, ibrono2a) = ajbrno3(l);
      } else if ((ibrono2b > 0)) {
        photrates(j, i, ibrono2b) = ajbrno3(l);
      }
      if ((ibrcl > 0)) photrates(j, i, ibrcl) = ajbrcl(l);
      if ((imebr > 0)) photrates(j, i, imebr) = ajch3br(l);
      if ((iccl4 > 0)) photrates(j, i, iccl4) = ajccl4(l);
      if ((if113 > 0)) photrates(j, i, if113) = ajf113(l);
      if ((imecl > 0)) photrates(j, i, imecl) = ajch3cl(l);
      if ((imcfm > 0)) photrates(j, i, imcfm) = ajmcfm(l);
      if ((if22 > 0)) photrates(j, i, if22) = ajf22(l);
      if ((ih1211 > 0)) photrates(j, i, ih1211) = ajf12b1(l);
      if ((ih1301 > 0)) photrates(j, i, ih1301) = ajf13b1(l);
      if ((icof2 > 0)) photrates(j, i, icof2) = ajcof2(l);
      if ((icofcl > 0)) photrates(j, i, icofcl) = ajcofcl(l);
      if ((ico2 > 0)) photrates(j, i, ico2) = ajco2(l);
      if ((icos > 0)) photrates(j, i, icos) = ajcos(l);
      if ((ichbr3 > 0)) photrates(j, i, ichbr3) = ajchbr3(l);
      if ((idbrm > 0)) photrates(j, i, idbrm) = ajdbrm(l);
      if ((ics2 > 0)) photrates(j, i, ics2) = ajcs2(l);
      if ((ih2so4 > 0)) photrates(j, i, ih2so4) = ajh2so4(l);
      if ((iso3 > 0)) photrates(j, i, iso3) = ajso3(l);
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
