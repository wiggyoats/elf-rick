// ukca_scenario_common (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_scenario_common.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_scenario_common_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/um/modules/umprintmgr.hpp"

namespace lfric::physics::uk {

// ukca_set_lbc_index (ukca_scenario_common.f90 lines 83-169)
void ukca_set_lbc_index(int n_lbc, std::string* lbc_spec_p) {
  using ukca_scenario_common_mod::icfcl3;
  using ukca_scenario_common_mod::icf2cl2;
  using ukca_scenario_common_mod::icf2clcfcl2;
  using ukca_scenario_common_mod::icf2clcf2cl;
  using ukca_scenario_common_mod::icf2clcf3;
  using ukca_scenario_common_mod::iccl4;
  using ukca_scenario_common_mod::imeccl3;
  using ukca_scenario_common_mod::ichf2cl;
  using ukca_scenario_common_mod::imecfcl2;
  using ukca_scenario_common_mod::imecf2cl;
  using ukca_scenario_common_mod::icf2clbr;
  using ukca_scenario_common_mod::icf2br2;
  using ukca_scenario_common_mod::icf3br;
  using ukca_scenario_common_mod::icf2brcf2br;
  using ukca_scenario_common_mod::imecl;
  using ukca_scenario_common_mod::imebr;
  using ukca_scenario_common_mod::ich2br2;
  using ukca_scenario_common_mod::icos;
  using ukca_scenario_common_mod::in2o;
  using ukca_scenario_common_mod::ich4;
  using ukca_scenario_common_mod::ico2;
  using ukca_scenario_common_mod::ih2;
  using ukca_scenario_common_mod::in2;
  using ukca_scenario_common_mod::icf3chf2;
  using ukca_scenario_common_mod::ich2fcf3;
  using ukca_scenario_common_mod::ichbr3;
  using ukca_scenario_common_mod::n_full_spc;
  using ukca_scenario_common_mod::full_lbc;
  V1<std::string> lbc_spec{lbc_spec_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_SET_LBC_INDEX";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_full_spc;
  for (i = 1; i <= _e1; ++i) {
    full_lbc(i) = 0.0;
  } }
  { const int _e2 = n_lbc;
  for (i = 1; i <= _e2; ++i) {
    { const auto _c3 = lbc_spec(i);
    if (fstreq(std::string(_c3), std::string("CFCl3     "))) {
      icfcl3 = i;
    }
    else if (fstreq(std::string(_c3), std::string("CF2Cl2    "))) {
      icf2cl2 = i;
    }
    else if (fstreq(std::string(_c3), std::string("CF2ClCFCl2"))) {
      icf2clcfcl2 = i;
    }
    else if (fstreq(std::string(_c3), std::string("CF2ClCF2Cl"))) {
      icf2clcf2cl = i;
    }
    else if (fstreq(std::string(_c3), std::string("CF2ClCF3  "))) {
      icf2clcf3 = i;
    }
    else if (fstreq(std::string(_c3), std::string("CCl4      "))) {
      iccl4 = i;
    }
    else if (fstreq(std::string(_c3), std::string("MeCCl3    "))) {
      imeccl3 = i;
    }
    else if (fstreq(std::string(_c3), std::string("CHF2Cl    "))) {
      ichf2cl = i;
    }
    else if (fstreq(std::string(_c3), std::string("MeCF2Cl   "))) {
      imecf2cl = i;
    }
    else if (fstreq(std::string(_c3), std::string("MeCFCl2   "))) {
      imecfcl2 = i;
    }
    else if (fstreq(std::string(_c3), std::string("CF2ClBr   "))) {
      icf2clbr = i;
    }
    else if (fstreq(std::string(_c3), std::string("CF2Br2    "))) {
      icf2br2 = i;
    }
    else if (fstreq(std::string(_c3), std::string("CF3Br     "))) {
      icf3br = i;
    }
    else if (fstreq(std::string(_c3), std::string("CF2BrCF2Br"))) {
      icf2brcf2br = i;
    }
    else if (fstreq(std::string(_c3), std::string("MeCl      "))) {
      imecl = i;
    }
    else if (fstreq(std::string(_c3), std::string("MeBr      "))) {
      imebr = i;
    }
    else if (fstreq(std::string(_c3), std::string("CH2Br2    "))) {
      ich2br2 = i;
    }
    else if (fstreq(std::string(_c3), std::string("COS       "))) {
      icos = i;
    }
    else if (fstreq(std::string(_c3), std::string("N2O       "))) {
      in2o = i;
    }
    else if (fstreq(std::string(_c3), std::string("CH4       "))) {
      ich4 = i;
    }
    else if (fstreq(std::string(_c3), std::string("CO2       "))) {
      ico2 = i;
    }
    else if (fstreq(std::string(_c3), std::string("H2        "))) {
      ih2 = i;
    }
    else if (fstreq(std::string(_c3), std::string("N2        "))) {
      in2 = i;
    }
    else if (fstreq(std::string(_c3), std::string("CF3CHF2   "))) {
      icf3chf2 = i;
    }
    else if (fstreq(std::string(_c3), std::string("CH2FCF3   "))) {
      ich2fcf3 = i;
    }
    else if (fstreq(std::string(_c3), std::string("CHBr3     "))) {
      ichbr3 = i;
    }
    }
  } }
  return;
}

// ukca_lump_lbcs (ukca_scenario_common.f90 lines 172-296)
void ukca_lump_lbcs(int n_spc, double* full_lbc_p) {
  using ukca_constants::c_cf2cl2;
  using ukca_constants::c_cf2clcfcl2;
  using ukca_constants::c_cf2clcf2cl;
  using ukca_constants::c_cf2clcf3;
  using ukca_constants::c_cfcl3;
  using ukca_constants::c_ccl4;
  using ukca_constants::c_meccl3;
  using ukca_constants::c_chf2cl;
  using ukca_constants::c_mecfcl2;
  using ukca_constants::c_mecf2cl;
  using ukca_constants::c_cf2clbr;
  using ukca_constants::c_mecl;
  using ukca_constants::c_mebr;
  using ukca_constants::c_cf2br2;
  using ukca_constants::c_cf3br;
  using ukca_constants::c_cf2brcf2br;
  using umprintmgr::prstatus_diag;
  using umprintmgr::printstatus;
  V1<double> full_lbc{full_lbc_p, 1};
  const int n_spc_cfc = 16;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_LUMP_LBCS";
  static A1<int> replace_cl = mk1<int>(1, {0, 0, 2, 2, 2, 1, 1, 2, 1, 1, 1, 0, 0, 0, 1, 0});
  static A1<int> replace_br = mk1<int>(1, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 16, 16, 16, 16, 0, 0});
  [[maybe_unused]] static A1<double> convfac_cl(1, n_spc_cfc);
  [[maybe_unused]] static A1<double> convfac_br(1, n_spc_cfc);
  static lg first = true;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ierr = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (first) {
    if ((n_spc < n_spc_cfc)) {
      throw std::runtime_error("ukca_lump_lbcs: lines 244-248 not ported (not run in the BOMEX reference)");
    }
    convfac_cl((1 + 0)) = 0.0;
    convfac_cl((1 + 1)) = 0.0;
    convfac_cl((1 + 2)) = ((1.5 * c_cf2cl2) / c_cf2clcfcl2);
    convfac_cl((1 + 3)) = (c_cf2cl2 / c_cf2clcf2cl);
    convfac_cl((1 + 4)) = ((0.5 * c_cf2cl2) / c_cf2clcf3);
    convfac_cl((1 + 5)) = ((1.3333 * c_cfcl3) / c_ccl4);
    convfac_cl((1 + 6)) = (c_cfcl3 / c_meccl3);
    convfac_cl((1 + 7)) = ((0.5 * c_cf2cl2) / c_chf2cl);
    convfac_cl((1 + 8)) = ((0.6667 * c_cfcl3) / c_mecfcl2);
    convfac_cl((1 + 9)) = ((0.3333 * c_cfcl3) / c_mecf2cl);
    convfac_cl((1 + 10)) = ((0.3333 * c_cfcl3) / c_cf2clbr);
    convfac_cl((1 + 11)) = 0.0;
    convfac_cl((1 + 12)) = 0.0;
    convfac_cl((1 + 13)) = 0.0;
    convfac_cl((1 + 14)) = ((0.3333 * c_cfcl3) / c_mecl);
    convfac_cl((1 + 15)) = 0.0;
    convfac_br((1 + 0)) = 0.0;
    convfac_br((1 + 1)) = 0.0;
    convfac_br((1 + 2)) = 0.0;
    convfac_br((1 + 3)) = 0.0;
    convfac_br((1 + 4)) = 0.0;
    convfac_br((1 + 5)) = 0.0;
    convfac_br((1 + 6)) = 0.0;
    convfac_br((1 + 7)) = 0.0;
    convfac_br((1 + 8)) = 0.0;
    convfac_br((1 + 9)) = 0.0;
    convfac_br((1 + 10)) = (c_mebr / c_cf2clbr);
    convfac_br((1 + 11)) = ((2.0 * c_mebr) / c_cf2br2);
    convfac_br((1 + 12)) = (c_mebr / c_cf3br);
    convfac_br((1 + 13)) = ((2.0 * c_mebr) / c_cf2brcf2br);
    convfac_br((1 + 14)) = 0.0;
    convfac_br((1 + 15)) = 0.0;
  }
  { const int _e3 = n_spc_cfc;
  for (i = 1; i <= _e3; ++i) {
    if ((replace_cl(i) > 0)) {
      full_lbc(replace_cl(i)) = (full_lbc(replace_cl(i)) + (convfac_cl(i) * full_lbc(i)));
    }
    if ((replace_br(i) > 0)) {
      full_lbc(replace_br(i)) = (full_lbc(replace_br(i)) + (convfac_br(i) * full_lbc(i)));
    }
  } }
  first = false;
  if ((printstatus >= prstatus_diag)) {
    throw std::runtime_error("ukca_lump_lbcs: lines 287-290 not ported (not run in the BOMEX reference)");
  }
  return;
}

// ukca_set_lbc_mmr (ukca_scenario_common.f90 lines 298-360)
void ukca_set_lbc_mmr(int n_bdy_vals, double* lbc_mmr_p) {
  using ukca_scenario_common_mod::icfcl3;
  using ukca_scenario_common_mod::icf2cl2;
  using ukca_scenario_common_mod::icf2clcfcl2;
  using ukca_scenario_common_mod::icf2clcf2cl;
  using ukca_scenario_common_mod::icf2clcf3;
  using ukca_scenario_common_mod::iccl4;
  using ukca_scenario_common_mod::imeccl3;
  using ukca_scenario_common_mod::ichf2cl;
  using ukca_scenario_common_mod::imecfcl2;
  using ukca_scenario_common_mod::imecf2cl;
  using ukca_scenario_common_mod::icf2clbr;
  using ukca_scenario_common_mod::icf2br2;
  using ukca_scenario_common_mod::icf3br;
  using ukca_scenario_common_mod::icf2brcf2br;
  using ukca_scenario_common_mod::imecl;
  using ukca_scenario_common_mod::imebr;
  using ukca_scenario_common_mod::ich2br2;
  using ukca_scenario_common_mod::icos;
  using ukca_scenario_common_mod::in2o;
  using ukca_scenario_common_mod::ich4;
  using ukca_scenario_common_mod::ico2;
  using ukca_scenario_common_mod::ih2;
  using ukca_scenario_common_mod::in2;
  using ukca_scenario_common_mod::icf3chf2;
  using ukca_scenario_common_mod::ich2fcf3;
  using ukca_scenario_common_mod::ichbr3;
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
  using ukca_scenario_common_mod::i_cf3chf2;
  using ukca_scenario_common_mod::i_ch2fcf3;
  using ukca_scenario_common_mod::i_chbr3;
  using ukca_scenario_common_mod::full_lbc;
  V1<double> lbc_mmr{lbc_mmr_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_SET_LBC_MMR";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_bdy_vals;
  for (i = 1; i <= _e1; ++i) {
    lbc_mmr(i) = 0.0;
  } }
  if ((icfcl3 > 0)) lbc_mmr(icfcl3) = full_lbc(i_cfcl3);
  if ((icf2cl2 > 0)) lbc_mmr(icf2cl2) = full_lbc(i_cf2cl2);
  if ((icf2clcfcl2 > 0)) lbc_mmr(icf2clcfcl2) = full_lbc(i_cf2clcfcl2);
  if ((icf2clcf2cl > 0)) lbc_mmr(icf2clcf2cl) = full_lbc(i_cf2clcf2cl);
  if ((icf2clcf3 > 0)) lbc_mmr(icf2clcf3) = full_lbc(i_cf2clcf3);
  if ((iccl4 > 0)) lbc_mmr(iccl4) = full_lbc(i_ccl4);
  if ((imeccl3 > 0)) lbc_mmr(imeccl3) = full_lbc(i_meccl3);
  if ((ichf2cl > 0)) lbc_mmr(ichf2cl) = full_lbc(i_chf2cl);
  if ((imecfcl2 > 0)) lbc_mmr(imecfcl2) = full_lbc(i_mecfcl2);
  if ((imecf2cl > 0)) lbc_mmr(imecf2cl) = full_lbc(i_mecf2cl);
  if ((icf2clbr > 0)) lbc_mmr(icf2clbr) = full_lbc(i_cf2clbr);
  if ((icf2br2 > 0)) lbc_mmr(icf2br2) = full_lbc(i_cf2br2);
  if ((icf3br > 0)) lbc_mmr(icf3br) = full_lbc(i_cf3br);
  if ((icf2brcf2br > 0)) lbc_mmr(icf2brcf2br) = full_lbc(i_cf2brcf2br);
  if ((imecl > 0)) lbc_mmr(imecl) = full_lbc(i_mecl);
  if ((imebr > 0)) lbc_mmr(imebr) = full_lbc(i_mebr);
  if ((ich2br2 > 0)) lbc_mmr(ich2br2) = full_lbc(i_ch2br2);
  if ((icos > 0)) lbc_mmr(icos) = full_lbc(i_cos);
  if ((in2o > 0)) lbc_mmr(in2o) = full_lbc(i_n2o);
  if ((ich4 > 0)) lbc_mmr(ich4) = full_lbc(i_ch4);
  if ((ico2 > 0)) lbc_mmr(ico2) = full_lbc(i_co2);
  if ((ih2 > 0)) lbc_mmr(ih2) = full_lbc(i_h2);
  if ((in2 > 0)) lbc_mmr(in2) = full_lbc(i_n2);
  if ((icf3chf2 > 0)) lbc_mmr(icf3chf2) = full_lbc(i_cf3chf2);
  if ((ich2fcf3 > 0)) lbc_mmr(ich2fcf3) = full_lbc(i_ch2fcf3);
  if ((ichbr3 > 0)) lbc_mmr(ichbr3) = full_lbc(i_chbr3);
  return;
}

}  // namespace lfric::physics::uk
