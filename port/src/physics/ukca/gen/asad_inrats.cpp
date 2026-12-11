// asad_inrats (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_inrats.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_chem_defs_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/asad_inrats_mod.hpp"

namespace lfric::physics::uk {

// asad_inrats_set_sp_lists (asad_inrats.f90 lines 82-320)
void asad_inrats_set_sp_lists() {
  using asad_mod::o1d_in_ss;
  using asad_mod::o3p_in_ss;
  using asad_mod::n_in_ss;
  using asad_mod::h_in_ss;
  using asad_mod::ctype;
  using asad_mod::family;
  using asad_mod::jpfm;
  using asad_mod::jpif;
  using asad_mod::jpna;
  using asad_mod::jpoo;
  using asad_mod::jpsp;
  using asad_mod::nadvt;
  using asad_mod::nltr3;
  using asad_mod::nltrf;
  using asad_mod::nnaf;
  using asad_mod::nodd;
  using asad_mod::ntr3;
  using asad_mod::ntrf;
  using asad_mod::nro2;
  using asad_mod::speci;
  using asad_mod::jpspec;
  using ukca_chem_defs_mod::chch_defs;
  using ukca_config_specification_mod::ukca_config;
  using asad_inrats_mod::iadv;
  using asad_inrats_mod::ispf;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_INRATS_SET_SP_LISTS";
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] A2<int> errcodes(1, jpspec, 1, 3);
  [[maybe_unused]] int inadv = uninit_value<int>();
  [[maybe_unused]] int iro2 = uninit_value<int>();
  [[maybe_unused]] int jadv = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] lg l_fa = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  o1d_in_ss = false;
  o3p_in_ss = false;
  n_in_ss = false;
  h_in_ss = false;
  { const int _e1 = jpspec;
  for (k = 1; k <= _e1; ++k) {
    if (((fstreq(std::string(chch_defs(k).speci), std::string("O(1D)     "))) && (fstreq(std::string(fsubstr(chch_defs(k).ctype, 1, 2)), std::string(jpna))))) o1d_in_ss = true;
    if (((fstreq(std::string(chch_defs(k).speci), std::string("O(3P)     "))) && (fstreq(std::string(fsubstr(chch_defs(k).ctype, 1, 2)), std::string(jpna))))) o3p_in_ss = true;
    if (((fstreq(std::string(chch_defs(k).speci), std::string("N         "))) && (fstreq(std::string(fsubstr(chch_defs(k).ctype, 1, 2)), std::string(jpna))))) n_in_ss = true;
    if (((fstreq(std::string(chch_defs(k).speci), std::string("H         "))) && (fstreq(std::string(fsubstr(chch_defs(k).ctype, 1, 2)), std::string(jpna))))) h_in_ss = true;
  } }
  if (((!o1d_in_ss) && ((((ukca_config.l_ukca_strat || ukca_config.l_ukca_stratcfc) || ukca_config.l_ukca_strattrop) || ukca_config.l_ukca_cristrat)))) {
    throw std::runtime_error("asad_inrats_set_sp_lists: lines 150-152 not ported (not run in the BOMEX reference)");
  }
  for (int _i2 = nltrf.lb(1); _i2 <= nltrf.ub(1); ++_i2)
    nltrf(_i2) = 0;
  for (int _i3 = nltr3.lb(1); _i3 <= nltr3.ub(1); ++_i3)
    nltr3(_i3) = 0;
  if ((chch_defs.size() != jpspec)) {
    throw std::runtime_error("asad_inrats_set_sp_lists: lines 161-166 not ported (not run in the BOMEX reference)");
  }
  { const int _e4 = jpspec;
  for (k = 1; k <= _e4; ++k) {
    speci(k) = chch_defs(k).speci;
    nodd(k) = chch_defs(k).nodd;
    ctype(k) = fsubstr(chch_defs(k).ctype, 1, 2);
    family(k) = chch_defs(k).family;
  } }
  iadv = 0;
  inadv = 0;
  ntrf = 0;
  nnaf = 0;
  ntr3 = 0;
  iro2 = 0;
  nro2 = 0;
  ispf = 0;
  for (int _i6 = 1; _i6 <= 3; ++_i6)
    for (int _i5 = 1; _i5 <= jpspec; ++_i5)
      errcodes(_i5, _i6) = 0;
  { const int _e7 = jpspec;
  for (js = 1; js <= _e7; ++js) {
    if (((!fstreq(std::string(ctype(js)), std::string(jpfm))) && (!fstreq(std::string(ctype(js)), std::string(jpif))))) family(js) = "          ";
    if ((fstreq(std::string(ctype(js)), std::string(jpsp)))) {
      throw std::runtime_error("asad_inrats_set_sp_lists: lines 191-203 not ported (not run in the BOMEX reference)");
    } else if ((fstreq(std::string(ctype(js)), std::string(jpoo)))) {
      throw std::runtime_error("asad_inrats_set_sp_lists: lines 207-244 not ported (not run in the BOMEX reference)");
    } else if ((fstreq(std::string(ctype(js)), std::string(jpna)))) {
      inadv = (inadv + 1);
      nnaf = (nnaf + 1);
      nadvt(inadv) = speci(js);
    } else if (((fstreq(std::string(ctype(js)), std::string(jpfm))) || (fstreq(std::string(ctype(js)), std::string(jpif))))) {
      throw std::runtime_error("asad_inrats_set_sp_lists: lines 252-280 not ported (not run in the BOMEX reference)");
    }
  } }
  if ([&]() { for (int _i8 = 1; _i8 <= jpspec; ++_i8) for (int _i9 = 1; _i9 <= 3; ++_i9) if ((errcodes(_i8, _i9) != 0)) return true; return false; }()) {
    throw std::runtime_error("asad_inrats_set_sp_lists: lines 286-314 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
