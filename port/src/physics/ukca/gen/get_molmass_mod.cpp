// get_molmass_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/get_molmass_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"

namespace lfric::physics::uk {

// get_molmass (get_molmass_mod.f90 lines 51-338)
double get_molmass(std::string species_name) {
  using ukca_constants::m_br;
  using ukca_constants::m_brcl;
  using ukca_constants::m_bro;
  using ukca_constants::m_brono2;
  using ukca_constants::m_c;
  using ukca_constants::m_c2h4;
  using ukca_constants::m_c2h6;
  using ukca_constants::m_c3h6;
  using ukca_constants::m_c3h8;
  using ukca_constants::m_c4h10;
  using ukca_constants::m_ccl4;
  using ukca_constants::m_cf2cl2;
  using ukca_constants::m_cf2clbr;
  using ukca_constants::m_cf2clcfcl2;
  using ukca_constants::m_cfcl3;
  using ukca_constants::m_ch2br2;
  using ukca_constants::m_ch4;
  using ukca_constants::m_chf2cl;
  using ukca_constants::m_cl;
  using ukca_constants::m_cl2o2;
  using ukca_constants::m_clo;
  using ukca_constants::m_clono2;
  using ukca_constants::m_co;
  using ukca_constants::m_cs2;
  using ukca_constants::m_dms;
  using ukca_constants::m_h2;
  using ukca_constants::m_h2s;
  using ukca_constants::m_hbr;
  using ukca_constants::m_hcho;
  using ukca_constants::m_hcl;
  using ukca_constants::m_hobr;
  using ukca_constants::m_hocl;
  using ukca_constants::m_isop;
  using ukca_constants::m_me2co;
  using ukca_constants::m_me2s;
  using ukca_constants::m_mebr;
  using ukca_constants::m_meccl3;
  using ukca_constants::m_mecho;
  using ukca_constants::m_mecl;
  using ukca_constants::m_meoh;
  using ukca_constants::m_monoterp;
  using ukca_constants::m_n2o;
  using ukca_constants::m_nh3;
  using ukca_constants::m_no;
  using ukca_constants::m_no2;
  using ukca_constants::m_oclo;
  using ukca_constants::m_ocs;
  using ukca_constants::m_oxylene;
  using ukca_constants::m_so2;
  using ukca_constants::m_so4;
  using ukca_constants::m_toluene;
  using ukca_constants::m_c2h2;
  using ukca_constants::m_tbut2ene;
  using ukca_constants::m_benzene;
  using ukca_constants::m_etoh;
  using ukca_constants::m_etcho;
  using ukca_constants::m_mek;
  using ukca_constants::m_hcooh;
  using ukca_constants::m_meco2h;
  using ukca_constants::m_hoch2cho;
  using ukca_constants::m_mp;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "GET_MOLMASS";
  [[maybe_unused]] int ierr = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  double get_molmass = uninit_value<double>();
  ierr = 0;
  { const auto _c1 = species_name;
  if (fstreq(std::string(_c1), std::string("NO2       ")) || fstreq(std::string(_c1), std::string("NOx       "))) {
    get_molmass = m_no2;
  }
  else if (fstreq(std::string(_c1), std::string("NO        ")) || fstreq(std::string(_c1), std::string("NO_aircrft"))) {
    get_molmass = m_no;
  }
  else if (fstreq(std::string(_c1), std::string("H2        ")) || fstreq(std::string(_c1), std::string("no_H2     "))) {
    get_molmass = m_h2;
  }
  else if (fstreq(std::string(_c1), std::string("NH3       "))) {
    get_molmass = m_nh3;
  }
  else if (fstreq(std::string(_c1), std::string("N2O       ")) || fstreq(std::string(_c1), std::string("no_N2O    "))) {
    get_molmass = m_n2o;
  }
  else if (fstreq(std::string(_c1), std::string("BC_fossil ")) || fstreq(std::string(_c1), std::string("BC_biofuel")) || fstreq(std::string(_c1), std::string("BC_biomass")) || fstreq(std::string(_c1), std::string("OM_fossil ")) || fstreq(std::string(_c1), std::string("OM_biofuel")) || fstreq(std::string(_c1), std::string("OM_biomass"))) {
    get_molmass = m_c;
  }
  else if (fstreq(std::string(_c1), std::string("MP_frgmnts")) || fstreq(std::string(_c1), std::string("MP_fibres "))) {
    get_molmass = m_mp;
  }
  else if (fstreq(std::string(_c1), std::string("SO2       ")) || fstreq(std::string(_c1), std::string("SO2_low   ")) || fstreq(std::string(_c1), std::string("SO2_high  ")) || fstreq(std::string(_c1), std::string("SO2_nat   "))) {
    get_molmass = m_so2;
  }
  else if (fstreq(std::string(_c1), std::string("DMS       "))) {
    get_molmass = m_dms;
  }
  else if (fstreq(std::string(_c1), std::string("Me2S      "))) {
    get_molmass = m_me2s;
  }
  else if (fstreq(std::string(_c1), std::string("SO4       "))) {
    get_molmass = m_so4;
  }
  else if (fstreq(std::string(_c1), std::string("COS       "))) {
    get_molmass = m_ocs;
  }
  else if (fstreq(std::string(_c1), std::string("H2S       "))) {
    get_molmass = m_h2s;
  }
  else if (fstreq(std::string(_c1), std::string("CS2       "))) {
    get_molmass = m_cs2;
  }
  else if (fstreq(std::string(_c1), std::string("CO        "))) {
    get_molmass = m_co;
  }
  else if (fstreq(std::string(_c1), std::string("CH4       "))) {
    get_molmass = m_ch4;
  }
  else if (fstreq(std::string(_c1), std::string("C2H6      "))) {
    get_molmass = m_c2h6;
  }
  else if (fstreq(std::string(_c1), std::string("C2H4      "))) {
    get_molmass = m_c2h4;
  }
  else if (fstreq(std::string(_c1), std::string("C3H8      "))) {
    get_molmass = m_c3h8;
  }
  else if (fstreq(std::string(_c1), std::string("C3H6      "))) {
    get_molmass = m_c3h6;
  }
  else if (fstreq(std::string(_c1), std::string("C4H10     "))) {
    get_molmass = m_c4h10;
  }
  else if (fstreq(std::string(_c1), std::string("MeOH      ")) || fstreq(std::string(_c1), std::string("CH3OH     "))) {
    get_molmass = m_meoh;
  }
  else if (fstreq(std::string(_c1), std::string("Me2CO     "))) {
    get_molmass = m_me2co;
  }
  else if (fstreq(std::string(_c1), std::string("HCHO      "))) {
    get_molmass = m_hcho;
  }
  else if (fstreq(std::string(_c1), std::string("MeCHO     "))) {
    get_molmass = m_mecho;
  }
  else if (fstreq(std::string(_c1), std::string("C5H8      "))) {
    get_molmass = m_isop;
  }
  else if (fstreq(std::string(_c1), std::string("Monoterp  ")) || fstreq(std::string(_c1), std::string("APINENE   ")) || fstreq(std::string(_c1), std::string("BPINENE   "))) {
    get_molmass = m_monoterp;
  }
  else if (fstreq(std::string(_c1), std::string("TOLUENE   "))) {
    get_molmass = m_toluene;
  }
  else if (fstreq(std::string(_c1), std::string("oXYLENE   "))) {
    get_molmass = m_oxylene;
  }
  else if (fstreq(std::string(_c1), std::string("MeCl      "))) {
    get_molmass = m_mecl;
  }
  else if (fstreq(std::string(_c1), std::string("MeCCl3    "))) {
    get_molmass = m_meccl3;
  }
  else if (fstreq(std::string(_c1), std::string("CCl4      "))) {
    get_molmass = m_ccl4;
  }
  else if (fstreq(std::string(_c1), std::string("CF2Cl2    "))) {
    get_molmass = m_cf2cl2;
  }
  else if (fstreq(std::string(_c1), std::string("CFCl3     "))) {
    get_molmass = m_cfcl3;
  }
  else if (fstreq(std::string(_c1), std::string("CF2ClCFCl2"))) {
    get_molmass = m_cf2clcfcl2;
  }
  else if (fstreq(std::string(_c1), std::string("CF2ClBr   "))) {
    get_molmass = m_cf2clbr;
  }
  else if (fstreq(std::string(_c1), std::string("CHF2Cl    "))) {
    get_molmass = m_chf2cl;
  }
  else if (fstreq(std::string(_c1), std::string("Cl        ")) || fstreq(std::string(_c1), std::string("TOT_Cl    "))) {
    get_molmass = m_cl;
  }
  else if (fstreq(std::string(_c1), std::string("ClO       ")) || fstreq(std::string(_c1), std::string("Clx       "))) {
    get_molmass = m_clo;
  }
  else if (fstreq(std::string(_c1), std::string("Cl2O2     "))) {
    get_molmass = m_cl2o2;
  }
  else if (fstreq(std::string(_c1), std::string("HCl       "))) {
    get_molmass = m_hcl;
  }
  else if (fstreq(std::string(_c1), std::string("HOCl      "))) {
    get_molmass = m_hocl;
  }
  else if (fstreq(std::string(_c1), std::string("ClONO2    "))) {
    get_molmass = m_clono2;
  }
  else if (fstreq(std::string(_c1), std::string("OClO      "))) {
    get_molmass = m_oclo;
  }
  else if (fstreq(std::string(_c1), std::string("MeBr      "))) {
    get_molmass = m_mebr;
  }
  else if (fstreq(std::string(_c1), std::string("CH2Br2    "))) {
    get_molmass = m_ch2br2;
  }
  else if (fstreq(std::string(_c1), std::string("Br        ")) || fstreq(std::string(_c1), std::string("TOT_Br    "))) {
    get_molmass = m_br;
  }
  else if (fstreq(std::string(_c1), std::string("BrO       ")) || fstreq(std::string(_c1), std::string("Brx       "))) {
    get_molmass = m_bro;
  }
  else if (fstreq(std::string(_c1), std::string("HBr       "))) {
    get_molmass = m_hbr;
  }
  else if (fstreq(std::string(_c1), std::string("HOBr      "))) {
    get_molmass = m_hobr;
  }
  else if (fstreq(std::string(_c1), std::string("BrONO2    "))) {
    get_molmass = m_brono2;
  }
  else if (fstreq(std::string(_c1), std::string("BrCl      "))) {
    get_molmass = m_brcl;
  }
  else if (fstreq(std::string(_c1), std::string("C2H2      "))) {
    get_molmass = m_c2h2;
  }
  else if (fstreq(std::string(_c1), std::string("TBUT2ENE  "))) {
    get_molmass = m_tbut2ene;
  }
  else if (fstreq(std::string(_c1), std::string("BENZENE   "))) {
    get_molmass = m_benzene;
  }
  else if (fstreq(std::string(_c1), std::string("EtOH      "))) {
    get_molmass = m_etoh;
  }
  else if (fstreq(std::string(_c1), std::string("EtCHO     "))) {
    get_molmass = m_etcho;
  }
  else if (fstreq(std::string(_c1), std::string("MEK       "))) {
    get_molmass = m_mek;
  }
  else if (fstreq(std::string(_c1), std::string("HCOOH     "))) {
    get_molmass = m_hcooh;
  }
  else if (fstreq(std::string(_c1), std::string("MeCO2H    "))) {
    get_molmass = m_meco2h;
  }
  else if (fstreq(std::string(_c1), std::string("HOCH2CHO  "))) {
    get_molmass = m_hoch2cho;
  }
  else if (fstreq(std::string(_c1), std::string("AGE       "))) {
    get_molmass = 1.0;
    ierr = (-1);
  }
  else if (fstreq(std::string(_c1), std::string("AGE OF AIR"))) {
    get_molmass = 1.0;
    ierr = (-1);
  }
  else if (fstreq(std::string(_c1), std::string("PASSIVE O3"))) {
    get_molmass = 1.0;
    ierr = (-1);
  }
  else if (fstreq(std::string(_c1), std::string("XXX       "))) {
    get_molmass = 1.0;
    ierr = (-1);
  }
  else {
    ierr = 1;
  }
  }
  if ((ierr != 0)) {
    throw std::runtime_error("get_molmass: lines 323-331 not ported (not run in the BOMEX reference)");
  }
  return get_molmass;
  return get_molmass;
}

}  // namespace lfric::physics::uk
