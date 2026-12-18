// asad_fyinit (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_fyinit.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_environment_fields_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/gen/asad_inicnt_col_mod.hpp"
#include "physics/ukca/gen/ukca_diurnal_oxidant.hpp"

namespace lfric::physics::uk {

// asad_fyinit (asad_fyinit.f90 lines 73-330)
void asad_fyinit(lg ofirst, int n_points, int ix, int jy, int nlev) {
  using asad_mod::ctype;
  using asad_mod::f;
  using asad_mod::ilcf;
  using asad_mod::ilct;
  using asad_mod::ilftr;
  using asad_mod::ilss;
  using asad_mod::jpoo;
  using asad_mod::jpcf;
  using asad_mod::jpco;
  using asad_mod::jpif;
  using asad_mod::jpna;
  using asad_mod::jpsp;
  using asad_mod::madvtr;
  using asad_mod::moffam;
  using asad_mod::nlmajmin;
  using asad_mod::peps;
  using asad_mod::speci;
  using asad_mod::tnd;
  using asad_mod::y;
  using asad_mod::jsro2;
  using asad_mod::jpspec;
  using ukca_config_specification_mod::ukca_config;
  using ukca_environment_fields_mod::atmospheric_h2;
  using ukca_environment_fields_mod::atmospheric_n2;
  using ukca_environment_fields_mod::atmospheric_o2;
  using ukca_environment_fields_mod::atmospheric_ch4;
  using ukca_constants::c_h2;
  using ukca_constants::c_n2;
  using ukca_constants::c_o2;
  using ukca_constants::c_ch4;
  const double fco2_default = 350.0e-6;
  const double fh2_default = 5.0e-7;
  const double fn2_default = 0.78084;
  const double fo2_default = 0.20945;
  const double fch4_default = 1.76e-6;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_FYINIT";
  [[maybe_unused]] static int iss = uninit_value<int>();
  [[maybe_unused]] static int ict = uninit_value<int>();
  [[maybe_unused]] static int iftr = uninit_value<int>();
  [[maybe_unused]] static int icf = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int istart = uninit_value<int>();
  [[maybe_unused]] int iend = uninit_value<int>();
  [[maybe_unused]] int ifam = uninit_value<int>();
  [[maybe_unused]] int itr = uninit_value<int>();
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] double peps10 = uninit_value<double>();
  [[maybe_unused]] double fch4 = uninit_value<double>();
  [[maybe_unused]] double fco2 = uninit_value<double>();
  [[maybe_unused]] double fh2 = uninit_value<double>();
  [[maybe_unused]] double fn2 = uninit_value<double>();
  [[maybe_unused]] double fo2 = uninit_value<double>();
  [[maybe_unused]] double zcnst = uninit_value<double>();
  static lg gonce = true;
  static lg first_pass = true;
  using ukca_environment_fields_mod::atmospheric_co2;
  using ukca_constants::c_co2;
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (first_pass) {
    if (gonce) {
      gonce = false;
      iss = 0;
      ict = 0;
      icf = 0;
      iftr = 0;
      { const int _e1 = jpspec;
      for (js = 1; js <= _e1; ++js) {
        if ((fstreq(std::string(ctype(js)), std::string(jpna)))) {
          iss = (iss + 1);
          ilss(iss) = js;
        }
        if ((fstreq(std::string(ctype(js)), std::string(jpco)))) {
          ict = (ict + 1);
          ilct(ict) = js;
        }
        if ((fstreq(std::string(ctype(js)), std::string(jpcf)))) {
          icf = (icf + 1);
          ilcf(icf) = js;
          if ((fstreq(std::string(speci(js)), std::string("RO2       ")))) jsro2 = js;
        }
        if ((((fstreq(std::string(ctype(js)), std::string(jpif))) || (fstreq(std::string(ctype(js)), std::string(jpsp)))) || (fstreq(std::string(ctype(js)), std::string(jpoo))))) {
          iftr = (iftr + 1);
          ilftr(iftr) = js;
        }
      } }
    }
    first_pass = false;
  }
  if (ofirst) {
    peps10 = (10.0 * peps);
    istart = nlmajmin(1);
    iend = nlmajmin(2);
    { const int _e2 = iend;
    for (j = istart; j <= _e2; ++j) {
      js = nlmajmin(j);
      ifam = moffam(js);
      { const int _e3 = n_points;
      for (jl = 1; jl <= _e3; ++jl) {
        y(jl, js) = f(jl, ifam);
      } }
    } }
    istart = nlmajmin(3);
    iend = nlmajmin(4);
    { const int _e4 = iend;
    for (j = istart; j <= _e4; ++j) {
      js = nlmajmin(j);
      { const int _e5 = n_points;
      for (jl = 1; jl <= _e5; ++jl) {
        y(jl, js) = peps10;
      } }
    } }
    { const int _e6 = iss;
    for (j = 1; j <= _e6; ++j) {
      js = ilss(j);
      { const int _e7 = n_points;
      for (jl = 1; jl <= _e7; ++jl) {
        y(jl, js) = peps10;
      } }
    } }
    fco2 = fco2_default;
    fch4 = fch4_default;
    fh2 = fh2_default;
    fo2 = fo2_default;
    fn2 = fn2_default;
    if (ukca_config.l_chem_environ_co2_scalar) {
      fco2 = (atmospheric_co2 / c_co2);
      if (ukca_config.l_chem_environ_co2_fld) fco2 = 0.0;
    }
    if (ukca_config.l_chem_environ_h2_scalar) fh2 = (atmospheric_h2 / c_h2);
    if (ukca_config.l_chem_environ_n2_scalar) fn2 = (atmospheric_n2 / c_n2);
    if (ukca_config.l_chem_environ_o2_scalar) fo2 = (atmospheric_o2 / c_o2);
    if (ukca_config.l_chem_environ_ch4_scalar) fch4 = (atmospheric_ch4 / c_ch4);
    { const int _e8 = ict;
    for (j = 1; j <= _e8; ++j) {
      js = ilct(j);
      if ((fstreq(std::string(speci(js)), std::string("N2        ")))) {
        zcnst = fn2;
      } else if ((fstreq(std::string(speci(js)), std::string("O2        ")))) {
        zcnst = fo2;
      } else if ((fstreq(std::string(speci(js)), std::string("CO2       ")))) {
        zcnst = fco2;
      } else if ((fstreq(std::string(speci(js)), std::string("H2        ")))) {
        zcnst = fh2;
      } else if ((fstreq(std::string(speci(js)), std::string("CH4       ")))) {
        zcnst = fch4;
      } else {
        throw std::runtime_error("asad_fyinit: lines 269-274 not ported (not run in the BOMEX reference)");
      }
      { const int _e9 = n_points;
      for (jl = 1; jl <= _e9; ++jl) {
        y(jl, js) = (zcnst * tnd(jl));
      } }
    } }
  }
  { const int _e10 = iftr;
  for (j = 1; j <= _e10; ++j) {
    js = ilftr(j);
    itr = madvtr(js);
    { const int _e11 = n_points;
    for (jl = 1; jl <= _e11; ++jl) {
      y(jl, js) = f(jl, itr);
    } }
  } }
  if (ofirst) {
    { const int _e12 = icf;
    for (j = 1; j <= _e12; ++j) {
      js = ilcf(j);
      if (ukca_config.l_ukca_asad_columns) {
        asad_inicnt_col(std::string(speci(js)), &y(1, js), n_points, ix, jy);
      } else {
        throw std::runtime_error("asad_fyinit: lines 310-310 not ported (not run in the BOMEX reference)");
      }
    } }
  }
  if ((ofirst && ((ukca_config.l_ukca_offline || ukca_config.l_ukca_offline_be)))) {
    { const int _e13 = icf;
    for (j = 1; j <= _e13; ++j) {
      js = ilcf(j);
      if (ukca_config.l_ukca_asad_columns) {
        ukca_set_diurnal_ox_col(std::string(speci(js)), &y(y.lb(1), js), n_points, ix, jy);
      } else {
        throw std::runtime_error("asad_fyinit: lines 323-323 not ported (not run in the BOMEX reference)");
      }
    } }
  }
  return;
}

}  // namespace lfric::physics::uk
