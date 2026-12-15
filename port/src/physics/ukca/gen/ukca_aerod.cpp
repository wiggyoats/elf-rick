// ukca_aerod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_aerod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"

namespace lfric::physics::uk {

// ukca_aerod (ukca_aerod.f90 lines 45-810)
void ukca_aerod(int row_length, int rows, int ntype, int npft, int nwater, double* t0_p, double* p0_p, double* hflx_p, double* u_s_p, double* canht_p, double* gsf_p, double* zbl_p, double* z0tile_p, double* resa_p, double* rb_p, double* so4_vd_p) {
  using asad_mod::ndepd;
  using asad_mod::speci;
  using asad_mod::nldepd;
  using asad_mod::jpdd;
  using ukca_config_specification_mod::ukca_config;
  using ukca_constants::m_alkaooh;
  using ukca_constants::m_aromooh;
  using ukca_constants::m_asoa;
  using ukca_constants::m_asvoc1;
  using ukca_constants::m_asvoc2;
  using ukca_constants::m_bsoa;
  using ukca_constants::m_bsvoc1;
  using ukca_constants::m_bsvoc2;
  using ukca_constants::m_buooh;
  using ukca_constants::m_dmso;
  using ukca_constants::m_etcho;
  using ukca_constants::m_h2o;
  using ukca_constants::m_h2so4;
  using ukca_constants::m_hbr;
  using ukca_constants::m_hobr;
  using ukca_constants::m_hcho;
  using ukca_constants::m_hcl;
  using ukca_constants::m_hocl;
  using ukca_constants::m_hono;
  using ukca_constants::m_isooh;
  using ukca_constants::m_isosoa;
  using ukca_constants::m_isosvoc1;
  using ukca_constants::m_isosvoc2;
  using ukca_constants::m_macr;
  using ukca_constants::m_macrooh;
  using ukca_constants::m_mecho;
  using ukca_constants::m_mecoch2ooh;
  using ukca_constants::m_mekooh;
  using ukca_constants::m_meoh;
  using ukca_constants::m_gly;
  using ukca_constants::m_mgly;
  using ukca_constants::m_monoterp;
  using ukca_constants::m_mpan;
  using ukca_constants::m_msa;
  using ukca_constants::m_mvkooh;
  using ukca_constants::m_nald;
  using ukca_constants::m_onitu;
  using ukca_constants::m_pan;
  using ukca_constants::m_ppan;
  using ukca_constants::m_sec_org;
  using ukca_constants::m_sec_org_i;
  using ukca_constants::m_etoh;
  using ukca_constants::m_proh;
  using ukca_constants::m_hoc2h4ooh;
  using ukca_constants::m_hoch2cho;
  using ukca_constants::m_etco3h;
  using ukca_constants::m_hoch2co3h;
  using ukca_constants::m_noa;
  using ukca_constants::m_hoc2h4no3;
  using ukca_constants::m_phan;
  using ukca_constants::m_rtx24no3;
  using ukca_constants::m_rn9no3;
  using ukca_constants::m_rn12no3;
  using ukca_constants::m_rn15no3;
  using ukca_constants::m_rn18no3;
  using ukca_constants::m_rtn28no3;
  using ukca_constants::m_rtn25no3;
  using ukca_constants::m_rtn23no3;
  using ukca_constants::m_rtx28no3;
  using ukca_constants::m_rtx22no3;
  using ukca_constants::m_rn16ooh;
  using ukca_constants::m_rn19ooh;
  using ukca_constants::m_rn14ooh;
  using ukca_constants::m_rn17ooh;
  using ukca_constants::m_nru14ooh;
  using ukca_constants::m_nru12ooh;
  using ukca_constants::m_rn9ooh;
  using ukca_constants::m_rn12ooh;
  using ukca_constants::m_rn15ooh;
  using ukca_constants::m_rn18ooh;
  using ukca_constants::m_nrn6ooh;
  using ukca_constants::m_nrn9ooh;
  using ukca_constants::m_nrn12ooh;
  using ukca_constants::m_ra13ooh;
  using ukca_constants::m_ra16ooh;
  using ukca_constants::m_ra19ooh;
  using ukca_constants::m_rtn28ooh;
  using ukca_constants::m_nrtn28ooh;
  using ukca_constants::m_rtn26ooh;
  using ukca_constants::m_rtn25ooh;
  using ukca_constants::m_rtn24ooh;
  using ukca_constants::m_rtn23ooh;
  using ukca_constants::m_rtn14ooh;
  using ukca_constants::m_rtn10ooh;
  using ukca_constants::m_rtx28ooh;
  using ukca_constants::m_rtx24ooh;
  using ukca_constants::m_rtx22ooh;
  using ukca_constants::m_nrtx28ooh;
  using ukca_constants::m_carb14;
  using ukca_constants::m_carb17;
  using ukca_constants::m_carb11a;
  using ukca_constants::m_carb10;
  using ukca_constants::m_carb13;
  using ukca_constants::m_carb16;
  using ukca_constants::m_carb9;
  using ukca_constants::m_carb12;
  using ukca_constants::m_carb15;
  using ukca_constants::m_ucarb12;
  using ukca_constants::m_nucarb12;
  using ukca_constants::m_udcarb8;
  using ukca_constants::m_udcarb11;
  using ukca_constants::m_udcarb14;
  using ukca_constants::m_tncarb26;
  using ukca_constants::m_tncarb10;
  using ukca_constants::m_tncarb12;
  using ukca_constants::m_tncarb11;
  using ukca_constants::m_ccarb12;
  using ukca_constants::m_tncarb15;
  using ukca_constants::m_rcooh25;
  using ukca_constants::m_txcarb24;
  using ukca_constants::m_txcarb22;
  using ukca_constants::m_ru12pan;
  using ukca_constants::m_rtn26pan;
  using ukca_constants::m_aroh14;
  using ukca_constants::m_aroh17;
  using ukca_constants::m_arnoh14;
  using ukca_constants::m_arnoh17;
  using ukca_constants::m_anhy;
  using ukca_constants::m_cri;
  using ukca_constants::m_air;
  using ukca_constants::m_iepox;
  using ukca_constants::m_hmml;
  using ukca_constants::m_hucarb9;
  using ukca_constants::m_hpucarb12;
  using ukca_constants::m_dhpcarb9;
  using ukca_constants::m_dhpr12ooh;
  using ukca_constants::m_dhcarb9;
  using ukca_constants::m_ru12no3;
  using ukca_constants::m_ru10no3;
  using ukca_constants::m_ra13no3;
  using ukca_constants::m_ra16no3;
  using ukca_constants::m_ra19no3;
  using planet_constants_mod::vkman;
  const auto& gg = planet_constants_mod::g;
  using ukca_config_constants_mod::rmol;
  V2<double> t0{t0_p, 1, (row_length), 1, (rows)};
  V2<double> p0{p0_p, 1, (row_length), 1, (rows)};
  V2<double> hflx{hflx_p, 1, (row_length), 1, (rows)};
  V2<double> u_s{u_s_p, 1, (row_length), 1, (rows)};
  V3<double> canht{canht_p, 1, (row_length), 1, (rows), 1, (npft)};
  V3<double> gsf{gsf_p, 1, (row_length), 1, (rows), 1, (ntype)};
  V2<double> zbl{zbl_p, 1, (row_length), 1, (rows)};
  V3<double> z0tile{z0tile_p, 1, (row_length), 1, (rows), 1, (ntype)};
  V3<double> resa{resa_p, 1, (row_length), 1, (rows), 1, (ntype)};
  V3<double> rb{rb_p, 1, (row_length), 1, (rows), 1, (jpdd)};
  V2<double> so4_vd{so4_vd_p, 1, (row_length), 1, (rows)};
  const double r_null = 1.0e50;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_AEROD";
  static lg first = true;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  static double cp = 1004.67;
  static double pr = 0.72;
  static double vair296 = 1830.0e-8;
  static double twoth = (2.0 / 3.0);
  static double zref = 50.0;
  static double d_h2o = 2.08e-5;
  [[maybe_unused]] double b0 = uninit_value<double>();
  [[maybe_unused]] double b1 = uninit_value<double>();
  [[maybe_unused]] double sc_pr = uninit_value<double>();
  [[maybe_unused]] static double reus = uninit_value<double>();
  [[maybe_unused]] static A1<double> d0;
  [[maybe_unused]] A2<double> l(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> rho_air(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> kva(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> ustar(1, row_length, 1, rows);
  [[maybe_unused]] A3<double> d(1, row_length, 1, rows, 1, npft);
  [[maybe_unused]] A3<double> z(1, row_length, 1, rows, 1, ntype);
  [[maybe_unused]] A3<double> psi(1, row_length, 1, rows, 1, ntype);
  [[maybe_unused]] double bl_l = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage;
  [[maybe_unused]] int icode = uninit_value<int>();
  if (first) {
    d0 = A1<double>(1, jpdd);
    for (int _i1 = d0.lb(1); _i1 <= d0.ub(1); ++_i1)
      d0(_i1) = (-1.0);
    { const int _e2 = ndepd;
    for (j = 1; j <= _e2; ++j) {
      { const auto _c3 = speci(nldepd(j));
      if (fstreq(std::string(_c3), std::string("O3        ")) || fstreq(std::string(_c3), std::string("NO2       ")) || fstreq(std::string(_c3), std::string("O3S       ")) || fstreq(std::string(_c3), std::string("NO3       "))) {
        d0(j) = 1.4e-5;
      }
      else if (fstreq(std::string(_c3), std::string("NO        "))) {
        if (ukca_config.l_fix_improve_drydep) {
          d0(j) = 2.3e-5;
        } else {
          d0(j) = 8.4e-5;
        }
      }
      else if (fstreq(std::string(_c3), std::string("HNO3      ")) || fstreq(std::string(_c3), std::string("HONO2     ")) || fstreq(std::string(_c3), std::string("ISON      ")) || fstreq(std::string(_c3), std::string("B2ndry    ")) || fstreq(std::string(_c3), std::string("A2ndry    ")) || fstreq(std::string(_c3), std::string("N2O5      ")) || fstreq(std::string(_c3), std::string("HO2NO2    ")) || fstreq(std::string(_c3), std::string("HNO4      ")) || fstreq(std::string(_c3), std::string("RU14NO3   "))) {
        d0(j) = 1.2e-5;
      }
      else if (fstreq(std::string(_c3), std::string("H2O2      ")) || fstreq(std::string(_c3), std::string("HOOH      "))) {
        d0(j) = 1.46e-5;
      }
      else if (fstreq(std::string(_c3), std::string("CH3OOH    ")) || fstreq(std::string(_c3), std::string("MeOOH     ")) || fstreq(std::string(_c3), std::string("HCOOH     "))) {
        d0(j) = 1.27e-5;
      }
      else if (fstreq(std::string(_c3), std::string("C2H5OOH   ")) || fstreq(std::string(_c3), std::string("EtOOH     ")) || fstreq(std::string(_c3), std::string("MeCO3H    ")) || fstreq(std::string(_c3), std::string("MeCO2H    ")) || fstreq(std::string(_c3), std::string("HACET     ")) || fstreq(std::string(_c3), std::string("CARB7     "))) {
        d0(j) = 1.12e-5;
      }
      else if (fstreq(std::string(_c3), std::string("n_C3H7OOH ")) || fstreq(std::string(_c3), std::string("i_C3H7OOH ")) || fstreq(std::string(_c3), std::string("n-PrOOH   ")) || fstreq(std::string(_c3), std::string("i-PrOOH   ")) || fstreq(std::string(_c3), std::string("PropeOOH  ")) || fstreq(std::string(_c3), std::string("RN10OOH   "))) {
        d0(j) = 1.01e-5;
      }
      else if (fstreq(std::string(_c3), std::string("MeCOCH2OOH"))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_mecoch2ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("ISOOH     ")) || fstreq(std::string(_c3), std::string("RU14OOH   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_isooh)));
      }
      else if (fstreq(std::string(_c3), std::string("HONO      "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_hono)));
      }
      else if (fstreq(std::string(_c3), std::string("MACROOH   ")) || fstreq(std::string(_c3), std::string("RU10OOH   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_macrooh)));
      }
      else if (fstreq(std::string(_c3), std::string("MEKOOH    ")) || fstreq(std::string(_c3), std::string("RN11OOH   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_mekooh)));
      }
      else if (fstreq(std::string(_c3), std::string("ALKAOOH   ")) || fstreq(std::string(_c3), std::string("RN8OOH    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_alkaooh)));
      }
      else if (fstreq(std::string(_c3), std::string("AROMOOH   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_aromooh)));
      }
      else if (fstreq(std::string(_c3), std::string("BSVOC1    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_bsvoc1)));
      }
      else if (fstreq(std::string(_c3), std::string("BSVOC2    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_bsvoc2)));
      }
      else if (fstreq(std::string(_c3), std::string("ASVOC1    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_asvoc1)));
      }
      else if (fstreq(std::string(_c3), std::string("ASVOC2    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_asvoc2)));
      }
      else if (fstreq(std::string(_c3), std::string("ISOSVOC1  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_isosvoc1)));
      }
      else if (fstreq(std::string(_c3), std::string("ISOSVOC2  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_isosvoc2)));
      }
      else if (fstreq(std::string(_c3), std::string("PAN       "))) {
        if (ukca_config.l_fix_improve_drydep) {
          d0(j) = (d_h2o * std::sqrt((m_h2o / m_pan)));
        } else {
          d0(j) = 0.31e-5;
        }
      }
      else if (fstreq(std::string(_c3), std::string("PPAN      "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_ppan)));
      }
      else if (fstreq(std::string(_c3), std::string("MPAN      "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_mpan)));
      }
      else if (fstreq(std::string(_c3), std::string("ONITU     "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_onitu)));
      }
      else if (fstreq(std::string(_c3), std::string("CO        "))) {
        d0(j) = 1.86e-5;
      }
      else if (fstreq(std::string(_c3), std::string("CH4       "))) {
        throw std::runtime_error("ukca_aerod: lines 353-358 not ported (not run in the BOMEX reference)");
      }
      else if (fstreq(std::string(_c3), std::string("NH3       "))) {
        d0(j) = 2.08e-5;
      }
      else if (fstreq(std::string(_c3), std::string("H2        "))) {
        d0(j) = 6.7e-5;
      }
      else if (fstreq(std::string(_c3), std::string("SO2       "))) {
        d0(j) = 1.2e-5;
      }
      else if (fstreq(std::string(_c3), std::string("DMSO      "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_dmso)));
      }
      else if (fstreq(std::string(_c3), std::string("Sec_Org   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_sec_org)));
      }
      else if (fstreq(std::string(_c3), std::string("SEC_ORG_I "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_sec_org_i)));
      }
      else if (fstreq(std::string(_c3), std::string("H2SO4     "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_h2so4)));
      }
      else if (fstreq(std::string(_c3), std::string("MSA       "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_msa)));
      }
      else if (fstreq(std::string(_c3), std::string("MVKOOH    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_mvkooh)));
      }
      else if (fstreq(std::string(_c3), std::string("s-BuOOH   ")) || fstreq(std::string(_c3), std::string("RN13OOH   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_buooh)));
      }
      else if (fstreq(std::string(_c3), std::string("ORGNIT    "))) {
        d0(j) = 1.0e-5;
      }
      else if (fstreq(std::string(_c3), std::string("BSOA      "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_bsoa)));
      }
      else if (fstreq(std::string(_c3), std::string("ASOA      "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_asoa)));
      }
      else if (fstreq(std::string(_c3), std::string("ISOSOA    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_isosoa)));
      }
      else if (fstreq(std::string(_c3), std::string("HCHO      "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_hcho)));
      }
      else if (fstreq(std::string(_c3), std::string("MeCHO     "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_mecho)));
      }
      else if (fstreq(std::string(_c3), std::string("EtCHO     "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_etcho)));
      }
      else if (fstreq(std::string(_c3), std::string("MACR      ")) || fstreq(std::string(_c3), std::string("UCARB10   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_macr)));
      }
      else if (fstreq(std::string(_c3), std::string("NALD      "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_nald)));
      }
      else if (fstreq(std::string(_c3), std::string("GLY       ")) || fstreq(std::string(_c3), std::string("CARB3     "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_gly)));
      }
      else if (fstreq(std::string(_c3), std::string("MGLY      ")) || fstreq(std::string(_c3), std::string("CARB6     "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_mgly)));
      }
      else if (fstreq(std::string(_c3), std::string("MeOH      "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_meoh)));
      }
      else if (fstreq(std::string(_c3), std::string("Monoterp  ")) || fstreq(std::string(_c3), std::string("APINENE   ")) || fstreq(std::string(_c3), std::string("BPINENE   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_monoterp)));
      }
      else if (fstreq(std::string(_c3), std::string("HBr       "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_hbr)));
      }
      else if (fstreq(std::string(_c3), std::string("HOBr      "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_hobr)));
      }
      else if (fstreq(std::string(_c3), std::string("HCl       "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_hcl)));
      }
      else if (fstreq(std::string(_c3), std::string("HOCl      "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_hocl)));
      }
      else if (fstreq(std::string(_c3), std::string("EtOH      "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_etoh)));
      }
      else if (fstreq(std::string(_c3), std::string("i-PrOH    ")) || fstreq(std::string(_c3), std::string("n-PrOH    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_proh)));
      }
      else if (fstreq(std::string(_c3), std::string("HOC2H4OOH "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_hoc2h4ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("HOCH2CHO  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_hoch2cho)));
      }
      else if (fstreq(std::string(_c3), std::string("EtCO3H    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_etco3h)));
      }
      else if (fstreq(std::string(_c3), std::string("HOCH2CO3H "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_hoch2co3h)));
      }
      else if (fstreq(std::string(_c3), std::string("PHAN      "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_phan)));
      }
      else if (fstreq(std::string(_c3), std::string("NOA       "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_noa)));
      }
      else if (fstreq(std::string(_c3), std::string("HOC2H4NO3 "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_hoc2h4no3)));
      }
      else if (fstreq(std::string(_c3), std::string("RTX24NO3  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rtx24no3)));
      }
      else if (fstreq(std::string(_c3), std::string("RN9NO3    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rn9no3)));
      }
      else if (fstreq(std::string(_c3), std::string("RN12NO3   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rn12no3)));
      }
      else if (fstreq(std::string(_c3), std::string("RN15NO3   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rn15no3)));
      }
      else if (fstreq(std::string(_c3), std::string("RN18NO3   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rn18no3)));
      }
      else if (fstreq(std::string(_c3), std::string("RTN28NO3  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rtn28no3)));
      }
      else if (fstreq(std::string(_c3), std::string("RTN25NO3  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rtn25no3)));
      }
      else if (fstreq(std::string(_c3), std::string("RTN23NO3  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rtn23no3)));
      }
      else if (fstreq(std::string(_c3), std::string("RTX28NO3  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rtx28no3)));
      }
      else if (fstreq(std::string(_c3), std::string("RTX22NO3  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rtx22no3)));
      }
      else if (fstreq(std::string(_c3), std::string("RN16OOH   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rn16ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RN19OOH   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rn19ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RN14OOH   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rn14ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RN17OOH   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rn17ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("NRU14OOH  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_nru14ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("NRU12OOH  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_nru12ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RN9OOH    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rn9ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RN12OOH   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rn12ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RN15OOH   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rn15ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RN18OOH   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rn18ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("NRN6OOH   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_nrn6ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("NRN9OOH   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_nrn9ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("NRN12OOH  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_nrn12ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RA13OOH   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_ra13ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RA16OOH   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_ra16ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RA19OOH   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_ra19ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RTN28OOH  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rtn28ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("NRTN28OOH "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_nrtn28ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RTN26OOH  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rtn26ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RTN25OOH  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rtn25ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RTN24OOH  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rtn24ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RTN23OOH  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rtn23ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RTN14OOH  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rtn14ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RTN10OOH  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rtn10ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RTX28OOH  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rtx28ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RTX24OOH  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rtx24ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("RTX22OOH  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rtx22ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("NRTX28OOH "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_nrtx28ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("CARB14    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_carb14)));
      }
      else if (fstreq(std::string(_c3), std::string("CARB17    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_carb17)));
      }
      else if (fstreq(std::string(_c3), std::string("CARB11A   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_carb11a)));
      }
      else if (fstreq(std::string(_c3), std::string("CARB10    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_carb10)));
      }
      else if (fstreq(std::string(_c3), std::string("CARB13    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_carb13)));
      }
      else if (fstreq(std::string(_c3), std::string("CARB16    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_carb16)));
      }
      else if (fstreq(std::string(_c3), std::string("CARB9     "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_carb9)));
      }
      else if (fstreq(std::string(_c3), std::string("CARB12    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_carb12)));
      }
      else if (fstreq(std::string(_c3), std::string("CARB15    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_carb15)));
      }
      else if (fstreq(std::string(_c3), std::string("UCARB12   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_ucarb12)));
      }
      else if (fstreq(std::string(_c3), std::string("NUCARB12  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_nucarb12)));
      }
      else if (fstreq(std::string(_c3), std::string("UDCARB8   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_udcarb8)));
      }
      else if (fstreq(std::string(_c3), std::string("UDCARB11  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_udcarb11)));
      }
      else if (fstreq(std::string(_c3), std::string("UDCARB14  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_udcarb14)));
      }
      else if (fstreq(std::string(_c3), std::string("TNCARB26  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_tncarb26)));
      }
      else if (fstreq(std::string(_c3), std::string("TNCARB10  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_tncarb10)));
      }
      else if (fstreq(std::string(_c3), std::string("TNCARB12  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_tncarb12)));
      }
      else if (fstreq(std::string(_c3), std::string("TNCARB11  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_tncarb11)));
      }
      else if (fstreq(std::string(_c3), std::string("CCARB12   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_ccarb12)));
      }
      else if (fstreq(std::string(_c3), std::string("TNCARB15  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_tncarb15)));
      }
      else if (fstreq(std::string(_c3), std::string("RCOOH25   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rcooh25)));
      }
      else if (fstreq(std::string(_c3), std::string("TXCARB24  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_txcarb24)));
      }
      else if (fstreq(std::string(_c3), std::string("TXCARB22  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_txcarb22)));
      }
      else if (fstreq(std::string(_c3), std::string("RU12PAN   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_ru12pan)));
      }
      else if (fstreq(std::string(_c3), std::string("RTN26PAN  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_rtn26pan)));
      }
      else if (fstreq(std::string(_c3), std::string("AROH14    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_aroh14)));
      }
      else if (fstreq(std::string(_c3), std::string("AROH17    "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_aroh17)));
      }
      else if (fstreq(std::string(_c3), std::string("ARNOH14   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_arnoh14)));
      }
      else if (fstreq(std::string(_c3), std::string("ARNOH17   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_arnoh17)));
      }
      else if (fstreq(std::string(_c3), std::string("ANHY      "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_anhy)));
      }
      else if (fstreq(std::string(_c3), std::string("IEPOX     "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_iepox)));
      }
      else if (fstreq(std::string(_c3), std::string("HMML      "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_hmml)));
      }
      else if (fstreq(std::string(_c3), std::string("HUCARB9   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_hucarb9)));
      }
      else if (fstreq(std::string(_c3), std::string("HPUCARB12 "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_hpucarb12)));
      }
      else if (fstreq(std::string(_c3), std::string("DHPCARB9  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_dhpcarb9)));
      }
      else if (fstreq(std::string(_c3), std::string("DHPR12OOH "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_dhpr12ooh)));
      }
      else if (fstreq(std::string(_c3), std::string("DHCARB9   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_dhcarb9)));
      }
      else if (fstreq(std::string(_c3), std::string("RU12NO3   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_ru12no3)));
      }
      else if (fstreq(std::string(_c3), std::string("RU10NO3  "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_ru10no3)));
      }
      else if (fstreq(std::string(_c3), std::string("RU12OOH   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_cri)));
      }
      else if (fstreq(std::string(_c3), std::string("RA13NO3   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_ra13no3)));
      }
      else if (fstreq(std::string(_c3), std::string("RA16NO3   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_ra16no3)));
      }
      else if (fstreq(std::string(_c3), std::string("RA19NO3   "))) {
        d0(j) = (d_h2o * std::sqrt((m_h2o / m_ra19no3)));
      }
      }
    } }
    { const int _e4 = ndepd;
    for (j = 1; j <= _e4; ++j) {
      if ((d0(j) < 0.0)) {
        throw std::runtime_error("ukca_aerod: lines 603-606 not ported (not run in the BOMEX reference)");
      }
    } }
    reus = (-(cp / ((vkman * gg))));
    first = false;
  }
  { const int _e5 = rows;
  for (k = 1; k <= _e5; ++k) {
    { const int _e6 = row_length;
    for (i = 1; i <= _e6; ++i) {
      rho_air(i, k) = ((m_air * p0(i, k)) / ((rmol * t0(i, k))));
      ustar(i, k) = u_s(i, k);
      if ((ustar(i, k) <= 0.0)) ustar(i, k) = 1.0e-2;
    } }
  } }
  { const int _e7 = npft;
  for (n = 1; n <= _e7; ++n) {
    { const int _e8 = rows;
    for (k = 1; k <= _e8; ++k) {
      { const int _e9 = row_length;
      for (i = 1; i <= _e9; ++i) {
        if ((canht(i, k, n) > 0.0)) {
          d(i, k, n) = (canht(i, k, n) * 0.70);
        } else {
          d(i, k, n) = 0.0;
        }
      } }
    } }
  } }
  { const int _e10 = ntype;
  for (n = 1; n <= _e10; ++n) {
    { const int _e11 = rows;
    for (k = 1; k <= _e11; ++k) {
      { const int _e12 = row_length;
      for (i = 1; i <= _e12; ++i) {
        if ((z0tile(i, k, n) <= 0.0)) z0tile(i, k, n) = 0.001;
        z(i, k, n) = zref;
      } }
    } }
  } }
  { const int _e13 = npft;
  for (n = 1; n <= _e13; ++n) {
    { const int _e14 = rows;
    for (k = 1; k <= _e14; ++k) {
      { const int _e15 = row_length;
      for (i = 1; i <= _e15; ++i) {
        z(i, k, n) = (zref - d(i, k, n));
      } }
    } }
  } }
  { const int _e16 = rows;
  for (k = 1; k <= _e16; ++k) {
    { const int _e17 = row_length;
    for (i = 1; i <= _e17; ++i) {
      kva(i, k) = (((vair296 - (4.83e-8 * ((296.0 - t0(i, k)))))) / rho_air(i, k));
      if ((gsf(i, k, nwater) > 0.0)) {
        z0tile(i, k, nwater) = (((kva(i, k) / ((9.1 * ustar(i, k))))) + (((0.016 * ustar(i, k)) * ustar(i, k)) / gg));
      }
    } }
  } }
  { const int _e18 = rows;
  for (k = 1; k <= _e18; ++k) {
    { const int _e19 = row_length;
    for (i = 1; i <= _e19; ++i) {
      if ((hflx(i, k) != 0.0)) {
        l(i, k) = ((((reus * t0(i, k)) * rho_air(i, k)) * (fipow(ustar(i, k), 3))) / hflx(i, k));
      } else {
        l(i, k) = 10000.0;
      }
    } }
  } }
  { const int _e20 = rows;
  for (k = 1; k <= _e20; ++k) {
    { const int _e21 = row_length;
    for (i = 1; i <= _e21; ++i) {
      if ((l(i, k) > 0.0)) {
        { const int _e22 = ntype;
        for (n = 1; n <= _e22; ++n) {
          psi(i, k, n) = (-((5.0 * ((z(i, k, n) - z0tile(i, k, n)))) / l(i, k)));
        } }
      } else {
        { const int _e23 = ntype;
        for (n = 1; n <= _e23; ++n) {
          b1 = frpow(((1.0 - (16.0 * ((z(i, k, n) / l(i, k)))))), 0.5);
          b0 = frpow(((1.0 - (16.0 * ((z0tile(i, k, n) / l(i, k)))))), 0.5);
          psi(i, k, n) = (2.0 * std::log((((1.0 + b1)) / ((1.0 + b0)))));
        } }
      }
    } }
  } }
  { const int _e24 = ntype;
  for (n = 1; n <= _e24; ++n) {
    { const int _e25 = rows;
    for (k = 1; k <= _e25; ++k) {
      { const int _e26 = row_length;
      for (i = 1; i <= _e26; ++i) {
        resa(i, k, n) = (((std::log((z(i, k, n) / z0tile(i, k, n))) - psi(i, k, n))) / ((vkman * ustar(i, k))));
      } }
    } }
  } }
  { const int _e27 = ndepd;
  for (j = 1; j <= _e27; ++j) {
    if ((((((fstreq(std::string(speci(nldepd(j))), std::string("ORGNIT    ")))) || ((fstreq(std::string(speci(nldepd(j))), std::string("ASOA      "))))) || ((fstreq(std::string(speci(nldepd(j))), std::string("BSOA      "))))) || ((fstreq(std::string(speci(nldepd(j))), std::string("ISOSOA    ")))))) {
      throw std::runtime_error("ukca_aerod: lines 748-752 not ported (not run in the BOMEX reference)");
    } else if ((d0(j) > 0.0)) {
      { const int _e28 = rows;
      for (k = 1; k <= _e28; ++k) {
        { const int _e29 = row_length;
        for (i = 1; i <= _e29; ++i) {
          sc_pr = (kva(i, k) / ((pr * d0(j))));
          rb(i, k, j) = ((frpow(sc_pr, twoth)) / ((vkman * ustar(i, k))));
        } }
      } }
    } else {
      throw std::runtime_error("ukca_aerod: lines 762-766 not ported (not run in the BOMEX reference)");
    }
  } }
  for (int _i31 = 1; _i31 <= rows; ++_i31)
    for (int _i30 = 1; _i30 <= row_length; ++_i30)
      so4_vd(_i30, _i31) = (1.0 / r_null);
  { const int _e32 = ndepd;
  for (j = 1; j <= _e32; ++j) {
    if ((((((fstreq(std::string(speci(nldepd(j))), std::string("ORGNIT    ")))) || ((fstreq(std::string(speci(nldepd(j))), std::string("ASOA      "))))) || ((fstreq(std::string(speci(nldepd(j))), std::string("BSOA      "))))) || ((fstreq(std::string(speci(nldepd(j))), std::string("ISOSOA    ")))))) {
      throw std::runtime_error("ukca_aerod: lines 787-804 not ported (not run in the BOMEX reference)");
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
