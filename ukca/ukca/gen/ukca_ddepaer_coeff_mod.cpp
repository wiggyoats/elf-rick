// ukca_ddepaer_coeff_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_ddepaer_coeff_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_ddepaer_coeff_mod.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"

namespace lfric::physics::uk {

// set_ddepaer_coeff (ukca_ddepaer_coeff_mod.f90 lines 107-283)
void set_ddepaer_coeff(lg l_improve_aero_drydep) {
  using umprintmgr::ummessage;
  using ukca_config_specification_mod::ukca_config;
  using ukca_ddepaer_coeff_mod::ls_soil;
  using ukca_ddepaer_coeff_mod::ls_water;
  using ukca_ddepaer_coeff_mod::ls_ocean;
  using ukca_ddepaer_coeff_mod::ls_ice;
  using ukca_ddepaer_coeff_mod::alpha;
  using ukca_ddepaer_coeff_mod::cr;
  using ukca_ddepaer_coeff_mod::yr;
  A1<double> cr_fix = mk1<double>(1, {0.002, 0.005, 0.002, 0.005, 0.005, 0.002, 0.002, 0.000, 0.000, 0.01, 0.01, 0.000, 0.000, 0.000, 0.01, 0.0035, 0.0035});
  A1<double> alpha_fix = mk1<double>(1, {1.0, 0.6, 1.1, 0.8, 0.8, 1.2, 1.2, 50.0, 50.0, 1.3, 2.0, 50.0, 100.0, 100.0, 1.5, 0.8, 0.85});
  A1<double> yr_fix = mk1<double>(1, {0.56, 0.58, 0.56, 0.56, 0.56, 0.54, 0.54, 0.54, 0.54, 0.54, 0.54, 0.54, 0.50, 0.50, 0.56, 0.57, 0.56});
  const int ntype_ddepaer = 9;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "SET_DDEPAER_COEFF";
  [[maybe_unused]] int ntype = uninit_value<int>();
  [[maybe_unused]] int errcode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (l_improve_aero_drydep) {
    throw std::runtime_error("set_ddepaer_coeff: lines 182-194 not ported (not run in the BOMEX reference)");
  } else {
    if (((((ukca_config.ntype == 27)) || ((ukca_config.ntype == 17))) || ((ukca_config.ntype == 13)))) {
      ntype = ukca_config.ntype;
    } else {
      ntype = ntype_ddepaer;
    }
    alpha = A1<double>(1, ntype);
    cr = A1<double>(1, ntype);
    yr = A1<double>(1, ntype);
    { const auto _c1 = ntype;
    if (_c1 == 9) {
      yr((yr.lb(1) + 0)) = 0.56;
      yr((yr.lb(1) + 1)) = 0.56;
      yr((yr.lb(1) + 2)) = 0.54;
      yr((yr.lb(1) + 3)) = 0.54;
      yr((yr.lb(1) + 4)) = 0.54;
      yr((yr.lb(1) + 5)) = 0.56;
      yr((yr.lb(1) + 6)) = 0.50;
      yr((yr.lb(1) + 7)) = 0.54;
      yr((yr.lb(1) + 8)) = 0.54;
      cr((cr.lb(1) + 0)) = 5.0e-3;
      cr((cr.lb(1) + 1)) = 5.0e-3;
      cr((cr.lb(1) + 2)) = 2.0e-3;
      cr((cr.lb(1) + 3)) = 2.0e-3;
      cr((cr.lb(1) + 4)) = 1.0e-2;
      cr((cr.lb(1) + 5)) = 1.0e-2;
      cr((cr.lb(1) + 6)) = 0.0e0;
      cr((cr.lb(1) + 7)) = 0.0e0;
      cr((cr.lb(1) + 8)) = 0.0e0;
      alpha((alpha.lb(1) + 0)) = 1.00;
      alpha((alpha.lb(1) + 1)) = 1.00;
      alpha((alpha.lb(1) + 2)) = 1.20;
      alpha((alpha.lb(1) + 3)) = 1.02;
      alpha((alpha.lb(1) + 4)) = 1.30;
      alpha((alpha.lb(1) + 5)) = 1.50;
      alpha((alpha.lb(1) + 6)) = 100.0;
      alpha((alpha.lb(1) + 7)) = 50.0;
      alpha((alpha.lb(1) + 8)) = 50.0;
    }
    else if (_c1 == 13 || _c1 == 17 || _c1 == 27) {
      yr((1 + 0)) = 0.56;
      yr((1 + 1)) = 0.58;
      yr((1 + 2)) = 0.58;
      yr((1 + 3)) = 0.56;
      yr((1 + 4)) = 0.56;
      yr((1 + 5)) = 0.54;
      cr((1 + 0)) = 7.0e-3;
      cr((1 + 1)) = 5.0e-3;
      cr((1 + 2)) = 5.0e-3;
      cr((1 + 3)) = 3.2e-3;
      cr((1 + 4)) = 2.0e-3;
      cr((1 + 5)) = 3.2e-3;
      alpha((1 + 0)) = 0.80;
      alpha((1 + 1)) = 0.60;
      alpha((1 + 2)) = 0.60;
      alpha((1 + 3)) = 1.10;
      alpha((1 + 4)) = 1.00;
      alpha((1 + 5)) = 1.20;
    }
    else {
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
      cmessage = "Unexpected value of NTYPE";
      errcode = (1000 + ntype);
      throw std::runtime_error("set_ddepaer_coeff: error exit (ereport)");
    }
    }
    { const auto _c8 = ntype;
    if (_c8 == 13) {
      yr((7 + 0)) = 0.54;
      yr((7 + 1)) = 0.54;
      yr((7 + 2)) = 0.54;
      yr((7 + 3)) = 0.56;
      yr((7 + 4)) = 0.50;
      yr((7 + 5)) = 0.54;
      yr((7 + 6)) = 0.54;
      cr((7 + 0)) = 3.2e-3;
      cr((7 + 1)) = 1.0e-2;
      cr((7 + 2)) = 1.0e-2;
      cr((7 + 3)) = 1.0e-2;
      cr((7 + 4)) = 0.0e0;
      cr((7 + 5)) = 0.0e0;
      cr((7 + 6)) = 0.0e0;
      alpha((7 + 0)) = 1.20;
      alpha((7 + 1)) = 1.30;
      alpha((7 + 2)) = 1.30;
      alpha((7 + 3)) = 1.50;
      alpha((7 + 4)) = 100.0;
      alpha((7 + 5)) = 50.0;
      alpha((7 + 6)) = 50.0;
    }
    else if (_c8 == 17 || _c8 == 27) {
      yr((7 + 0)) = 0.54;
      yr((7 + 1)) = 0.54;
      yr((7 + 2)) = 0.54;
      yr((7 + 3)) = 0.54;
      yr((7 + 4)) = 0.54;
      yr((7 + 5)) = 0.54;
      yr((7 + 6)) = 0.54;
      yr((7 + 7)) = 0.56;
      yr((7 + 8)) = 0.50;
      yr((7 + 9)) = 0.54;
      yr((7 + 10)) = 0.54;
      cr((7 + 0)) = 3.2e-3;
      cr((7 + 1)) = 3.2e-3;
      cr((7 + 2)) = 3.2e-3;
      cr((7 + 3)) = 3.2e-3;
      cr((7 + 4)) = 3.2e-3;
      cr((7 + 5)) = 1.0e-2;
      cr((7 + 6)) = 1.0e-2;
      cr((7 + 7)) = 1.0e-2;
      cr((7 + 8)) = 0.0e0;
      cr((7 + 9)) = 0.0e0;
      cr((7 + 10)) = 0.0e0;
      alpha((7 + 0)) = 1.20;
      alpha((7 + 1)) = 1.20;
      alpha((7 + 2)) = 1.20;
      alpha((7 + 3)) = 1.20;
      alpha((7 + 4)) = 1.20;
      alpha((7 + 5)) = 1.30;
      alpha((7 + 6)) = 1.30;
      alpha((7 + 7)) = 1.50;
      alpha((7 + 8)) = 100.0;
      alpha((7 + 9)) = 50.0;
      alpha((7 + 10)) = 50.0;
    }
    }
    if ((ntype == 27)) {
      yr((18 + 0)) = 0.54;
      yr((18 + 1)) = 0.54;
      yr((18 + 2)) = 0.54;
      yr((18 + 3)) = 0.54;
      yr((18 + 4)) = 0.54;
      yr((18 + 5)) = 0.54;
      yr((18 + 6)) = 0.54;
      yr((18 + 7)) = 0.54;
      yr((18 + 8)) = 0.54;
      yr((18 + 9)) = 0.54;
      cr((18 + 0)) = 0.0e0;
      cr((18 + 1)) = 0.0e0;
      cr((18 + 2)) = 0.0e0;
      cr((18 + 3)) = 0.0e0;
      cr((18 + 4)) = 0.0e0;
      cr((18 + 5)) = 0.0e0;
      cr((18 + 6)) = 0.0e0;
      cr((18 + 7)) = 0.0e0;
      cr((18 + 8)) = 0.0e0;
      cr((18 + 9)) = 0.0e0;
      alpha((18 + 0)) = 50.0;
      alpha((18 + 1)) = 50.0;
      alpha((18 + 2)) = 50.0;
      alpha((18 + 3)) = 50.0;
      alpha((18 + 4)) = 50.0;
      alpha((18 + 5)) = 50.0;
      alpha((18 + 6)) = 50.0;
      alpha((18 + 7)) = 50.0;
      alpha((18 + 8)) = 50.0;
      alpha((18 + 9)) = 50.0;
    }
    ls_water = 7;
    ls_ocean = 7;
    ls_soil = 8;
    ls_ice = 9;
  }
  return;
}

}  // namespace lfric::physics::uk
