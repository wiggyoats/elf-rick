// ukca_scenario_prescribed (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_scenario_prescribed.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_environment_fields_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_scenario_common_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/gen/ukca_scenario_common.hpp"

namespace lfric::physics::uk {

// ukca_scenario_prescribed (ukca_scenario_prescribed.f90 lines 55-231)
void ukca_scenario_prescribed(int n_lbc_specs, std::string* lbc_specs_p, double* lbc_mmr_p, lg perform_lumping) {
  using ukca_environment_fields_mod::atmospheric_ccl4;
  using ukca_environment_fields_mod::atmospheric_cfc113;
  using ukca_environment_fields_mod::atmospheric_cfc114;
  using ukca_environment_fields_mod::atmospheric_cfc115;
  using ukca_environment_fields_mod::atmospheric_cfc11;
  using ukca_environment_fields_mod::atmospheric_cfc12;
  using ukca_environment_fields_mod::atmospheric_ch2br2;
  using ukca_environment_fields_mod::atmospheric_ch4;
  using ukca_environment_fields_mod::atmospheric_co2;
  using ukca_environment_fields_mod::atmospheric_cos;
  using ukca_environment_fields_mod::atmospheric_h1202;
  using ukca_environment_fields_mod::atmospheric_h1211;
  using ukca_environment_fields_mod::atmospheric_h1301;
  using ukca_environment_fields_mod::atmospheric_h2;
  using ukca_environment_fields_mod::atmospheric_h2402;
  using ukca_environment_fields_mod::atmospheric_hfc125;
  using ukca_environment_fields_mod::atmospheric_hfc134a;
  using ukca_environment_fields_mod::atmospheric_hcfc141b;
  using ukca_environment_fields_mod::atmospheric_hcfc142b;
  using ukca_environment_fields_mod::atmospheric_hcfc22;
  using ukca_environment_fields_mod::atmospheric_mebr;
  using ukca_environment_fields_mod::atmospheric_meccl3;
  using ukca_environment_fields_mod::atmospheric_mecl;
  using ukca_environment_fields_mod::atmospheric_n2o;
  using ukca_environment_fields_mod::atmospheric_chbr3;
  using ukca_environment_fields_mod::atmospheric_n2;
  using ukca_constants::c_mebr;
  using ukca_scenario_common_mod::ich2br2;
  using ukca_scenario_common_mod::i_cfcl3;
  using ukca_scenario_common_mod::i_cf2cl2;
  using ukca_scenario_common_mod::i_cf2clcfcl2;
  using ukca_scenario_common_mod::i_cf2clcf2cl;
  using ukca_scenario_common_mod::i_cf2clcf3;
  using ukca_scenario_common_mod::i_ccl4;
  using ukca_scenario_common_mod::i_meccl3;
  using ukca_scenario_common_mod::i_chf2cl;
  using ukca_scenario_common_mod::i_mecfcl2;
  using ukca_scenario_common_mod::i_mecf2cl;
  using ukca_scenario_common_mod::i_cf2clbr;
  using ukca_scenario_common_mod::i_cf2br2;
  using ukca_scenario_common_mod::i_cf3br;
  using ukca_scenario_common_mod::i_chbr3;
  using ukca_scenario_common_mod::i_cf3chf2;
  using ukca_scenario_common_mod::i_ch2fcf3;
  using ukca_scenario_common_mod::i_cf2brcf2br;
  using ukca_scenario_common_mod::i_mecl;
  using ukca_scenario_common_mod::i_mebr;
  using ukca_scenario_common_mod::i_ch2br2;
  using ukca_scenario_common_mod::i_cos;
  using ukca_scenario_common_mod::i_n2o;
  using ukca_scenario_common_mod::i_ch4;
  using ukca_scenario_common_mod::i_co2;
  using ukca_scenario_common_mod::i_h2;
  using ukca_scenario_common_mod::i_n2;
  using ukca_scenario_common_mod::n_full_spc;
  using ukca_scenario_common_mod::full_lbc;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_oper;
  V1<std::string> lbc_specs{lbc_specs_p, 1};
  V1<double> lbc_mmr{lbc_mmr_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_SCENARIO_PRESCRIBED";
  static lg first = true;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (first) {
    if ((printstatus >= prstatus_oper)) {
      throw std::runtime_error("ukca_scenario_prescribed: lines 108-151 not ported (not run in the BOMEX reference)");
    }
    ukca_set_lbc_index(n_lbc_specs, ptr(lbc_specs));
    first = false;
  }
  full_lbc(i_cfcl3) = atmospheric_cfc11;
  full_lbc(i_cf2cl2) = atmospheric_cfc12;
  full_lbc(i_cf2clcfcl2) = atmospheric_cfc113;
  full_lbc(i_cf2clcf2cl) = atmospheric_cfc114;
  full_lbc(i_cf2clcf3) = atmospheric_cfc115;
  full_lbc(i_ccl4) = atmospheric_ccl4;
  full_lbc(i_meccl3) = atmospheric_meccl3;
  full_lbc(i_chf2cl) = atmospheric_hcfc22;
  full_lbc(i_mecfcl2) = atmospheric_hcfc141b;
  full_lbc(i_mecf2cl) = atmospheric_hcfc142b;
  full_lbc(i_cf2clbr) = atmospheric_h1211;
  full_lbc(i_cf2br2) = atmospheric_h1202;
  full_lbc(i_cf3br) = atmospheric_h1301;
  full_lbc(i_cf2brcf2br) = atmospheric_h2402;
  full_lbc(i_mecl) = atmospheric_mecl;
  full_lbc(i_mebr) = atmospheric_mebr;
  if ((ich2br2 == 0)) {
    full_lbc(i_mebr) = (full_lbc(i_mebr) + (5.0e-12 * c_mebr));
  }
  full_lbc(i_ch2br2) = atmospheric_ch2br2;
  full_lbc(i_cos) = atmospheric_cos;
  full_lbc(i_n2o) = atmospheric_n2o;
  full_lbc(i_ch4) = atmospheric_ch4;
  full_lbc(i_co2) = atmospheric_co2;
  full_lbc(i_h2) = atmospheric_h2;
  full_lbc(i_n2) = atmospheric_n2;
  full_lbc(i_chbr3) = atmospheric_chbr3;
  full_lbc(i_cf3chf2) = atmospheric_hfc125;
  full_lbc(i_ch2fcf3) = atmospheric_hfc134a;
  if (perform_lumping) {
    ukca_lump_lbcs(n_full_spc, ptr(full_lbc));
  }
  ukca_set_lbc_mmr(n_lbc_specs, ptr(lbc_mmr));
  return;
}

}  // namespace lfric::physics::uk
