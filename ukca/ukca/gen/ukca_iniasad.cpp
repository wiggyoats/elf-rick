// ukca_iniasad (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_iniasad.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_chem_defs_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/gen/asad_mod.hpp"
#include "physics/ukca/gen/asad_cinit.hpp"

namespace lfric::physics::uk {

// ukca_iniasad (ukca_iniasad.f90 lines 50-162)
void ukca_iniasad(int npoints) {
  using ukca_chem_defs_mod::chch_defs;
  using asad_mod::ldepd;
  using asad_mod::ldepw;
  using asad_mod::ih_o3;
  using asad_mod::ih_h2o2;
  using asad_mod::ih_hno3;
  using asad_mod::ih_so2;
  using asad_mod::jpspec;
  using asad_mod::jpdd;
  using asad_mod::jpdw;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_oper;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_INIASAD";
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int iw = uninit_value<int>();
  [[maybe_unused]] A1<int> jerr(1, jpspec);
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((printstatus >= prstatus_oper)) {
    throw std::runtime_error("ukca_iniasad: lines 86-98 not ported (not run in the BOMEX reference)");
  }
  asad_mod_init(npoints);
  for (int _i1 = ldepd.lb(1); _i1 <= ldepd.ub(1); ++_i1)
    ldepd(_i1) = false;
  for (int _i2 = ldepw.lb(1); _i2 <= ldepw.ub(1); ++_i2)
    ldepw(_i2) = false;
  { const int _e3 = jpspec;
  for (k = 1; k <= _e3; ++k) {
    ldepd(k) = ((chch_defs(k).switch1 == 1));
    ldepw(k) = ((chch_defs(k).switch2 == 1));
  } }
  iw = 0;
  ih_o3 = 0;
  ih_h2o2 = 0;
  ih_hno3 = 0;
  ih_so2 = 0;
  { const int _e4 = jpspec;
  for (k = 1; k <= _e4; ++k) {
    if (ldepw(k)) iw = (iw + 1);
    if (((fstreq(std::string(chch_defs(k).speci), std::string("O3        "))) && ldepw(k))) ih_o3 = iw;
    if (((fstreq(std::string(chch_defs(k).speci), std::string("H2O2      "))) && ldepw(k))) ih_h2o2 = iw;
    if (((((fstreq(std::string(chch_defs(k).speci), std::string("HONO2     "))) || (fstreq(std::string(chch_defs(k).speci), std::string("HNO3      "))))) && ldepw(k))) ih_hno3 = iw;
    if (((fstreq(std::string(chch_defs(k).speci), std::string("SO2       "))) && ldepw(k))) ih_so2 = iw;
  } }
  if ((chch_defs.size() != jpspec)) {
    throw std::runtime_error("ukca_iniasad: lines 131-135 not ported (not run in the BOMEX reference)");
  }
  for (int _i5 = 1; _i5 <= jpspec; ++_i5)
    jerr(_i5) = 0;
  for (int _i6 = 1; _i6 <= jpspec; ++_i6)
    if ((ldepd((_i6 - (1) + (ldepd.lb(1)))))) jerr(_i6) = 1;
  if (([&]() { int _sum8 = 0; for (int _i7 = 1; _i7 <= jpspec; ++_i7)  _sum8 += (jerr(_i7)); return _sum8; }() != jpdd)) {
    throw std::runtime_error("ukca_iniasad: lines 141-145 not ported (not run in the BOMEX reference)");
  }
  for (int _i9 = 1; _i9 <= jpspec; ++_i9)
    jerr(_i9) = 0;
  for (int _i10 = 1; _i10 <= jpspec; ++_i10)
    if ((ldepw((_i10 - (1) + (ldepw.lb(1)))))) jerr(_i10) = 1;
  if (([&]() { int _sum12 = 0; for (int _i11 = 1; _i11 <= jpspec; ++_i11)  _sum12 += (jerr(_i11)); return _sum12; }() != jpdw)) {
    throw std::runtime_error("ukca_iniasad: lines 151-155 not ported (not run in the BOMEX reference)");
  }
  asad_cinit();
  return;
}

// ukca_iniasad_spatial_vars (ukca_iniasad.f90 lines 166-190)
void ukca_iniasad_spatial_vars(int npoints) {
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_INIASAD_SPATIAL_VARS";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  asad_mod_init_spatial_vars(npoints);
  return;
}

// ukca_delasad_spatial_vars (ukca_iniasad.f90 lines 194-216)
void ukca_delasad_spatial_vars() {
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_DELASAD_SPATIAL_VARS";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  asad_mod_dealloc_spatial_vars();
  return;
}

}  // namespace lfric::physics::uk
