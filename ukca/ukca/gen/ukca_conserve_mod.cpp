// ukca_conserve_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_conserve_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"

namespace lfric::physics::uk {

// ukca_conserve (ukca_conserve_mod.f90 lines 53-681)
void ukca_conserve(int row_length, int rows, int model_levels, int ntracers, double* tracers_p, double* pres_p, double* drain_p, double* crain_p, lg direction) {
  using asad_mod::advt;
  using asad_mod::jpctr;
  using ukca_constants::c_cf2cl2;
  using ukca_constants::c_cfcl3;
  using ukca_constants::c_clo;
  using ukca_constants::c_cl;
  using ukca_constants::c_cl2o2;
  using ukca_constants::c_hcl;
  using ukca_constants::c_hocl;
  using ukca_constants::c_oclo;
  using ukca_constants::c_brcl;
  using ukca_constants::c_clono2;
  using ukca_constants::c_ccl4;
  using ukca_constants::c_cf2clcfcl2;
  using ukca_constants::c_bro;
  using ukca_constants::c_br;
  using ukca_constants::c_hobr;
  using ukca_constants::c_brono2;
  using ukca_constants::c_mebr;
  using ukca_constants::c_hbr;
  using ukca_constants::c_cf3br;
  using ukca_constants::c_h2o;
  using ukca_constants::c_ch4;
  using ukca_constants::c_h2;
  using ukca_constants::c_ho2no2;
  using ukca_constants::c_hono2;
  using ukca_constants::c_h2o2;
  using ukca_constants::c_hcho;
  using ukca_constants::c_meooh;
  using ukca_constants::c_hono;
  using ukca_constants::c_c2h6;
  using ukca_constants::c_etooh;
  using ukca_constants::c_mecho;
  using ukca_constants::c_pan;
  using ukca_constants::c_c3h8;
  using ukca_constants::c_prooh;
  using ukca_constants::c_etcho;
  using ukca_constants::c_mecoch2ooh;
  using ukca_constants::c_ppan;
  using ukca_constants::c_meono2;
  using ukca_constants::c_h;
  using ukca_constants::c_oh;
  using ukca_constants::c_ho2;
  using ukca_constants::c_meoo;
  using ukca_constants::c_etoo;
  using ukca_constants::c_proo;
  using ukca_constants::c_etco3;
  using ukca_constants::c_mecoch2oo;
  using ukca_config_specification_mod::ukca_config;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_normal;
  using umprintmgr::prstatus_oper;
  V4<double> tracers{tracers_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (ntracers)};
  V3<double> pres{pres_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> drain{drain_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> crain{crain_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  const int max_comp = 50;
  const double adjust_pres = 500.0;
  const double washout_limit = 10000.0;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_CONSERVE";
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  static int n_toth = 0;
  static int n_n2o = 0;
  static lg firstcall = true;
  [[maybe_unused]] static int ncl_tracers = uninit_value<int>();
  [[maybe_unused]] static int nbr_tracers = uninit_value<int>();
  [[maybe_unused]] static int nh_tracers = uninit_value<int>();
  [[maybe_unused]] static A3<double> total_cl;
  [[maybe_unused]] static A3<double> total_br;
  [[maybe_unused]] static A3<double> total_h;
  [[maybe_unused]] static A1<int> cl_tracers(1, max_comp);
  [[maybe_unused]] static A1<int> br_tracers(1, max_comp);
  [[maybe_unused]] static A1<int> h_tracers(1, max_comp);
  [[maybe_unused]] static A1<double> c_cl_tracers(1, max_comp);
  [[maybe_unused]] static A1<double> c_br_tracers(1, max_comp);
  [[maybe_unused]] static A1<double> c_h_tracers(1, max_comp);
  [[maybe_unused]] static A1<double> cl_validity(1, max_comp);
  [[maybe_unused]] static A1<double> br_validity(1, max_comp);
  [[maybe_unused]] static A1<double> h_validity(1, max_comp);
  [[maybe_unused]] static A1<lg> contains_bromine(1, max_comp);
  [[maybe_unused]] static A1<lg> do_not_change(1, max_comp);
  [[maybe_unused]] A3<double> corrfac;
  [[maybe_unused]] int errcode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (firstcall) {
    if ((ntracers != jpctr)) {
      throw std::runtime_error("ukca_conserve: lines 178-183 not ported (not run in the BOMEX reference)");
    }
    ncl_tracers = 0;
    nbr_tracers = 0;
    nh_tracers = 0;
    for (int _i1 = 1; _i1 <= max_comp; ++_i1)
      contains_bromine(_i1) = false;
    for (int _i2 = 1; _i2 <= max_comp; ++_i2)
      do_not_change(_i2) = false;
    for (int _i3 = 1; _i3 <= max_comp; ++_i3)
      cl_tracers(_i3) = 0;
    for (int _i4 = 1; _i4 <= max_comp; ++_i4)
      br_tracers(_i4) = 0;
    for (int _i5 = 1; _i5 <= max_comp; ++_i5)
      h_tracers(_i5) = 0;
    for (int _i6 = 1; _i6 <= max_comp; ++_i6)
      cl_validity(_i6) = 1.0;
    for (int _i7 = 1; _i7 <= max_comp; ++_i7)
      br_validity(_i7) = 1.0;
    for (int _i8 = 1; _i8 <= max_comp; ++_i8)
      h_validity(_i8) = 1.0;
    for (int _i9 = 1; _i9 <= max_comp; ++_i9)
      c_br_tracers(_i9) = 0.0;
    for (int _i10 = 1; _i10 <= max_comp; ++_i10)
      c_cl_tracers(_i10) = 0.0;
    for (int _i11 = 1; _i11 <= max_comp; ++_i11)
      c_h_tracers(_i11) = 0.0;
    { const int _e12 = jpctr;
    for (m = 1; m <= _e12; ++m) {
      { const auto _c13 = advt(m);
      if (fstreq(std::string(_c13), std::string("CF2Cl2    "))) {
        ncl_tracers = (ncl_tracers + 1);
        cl_tracers(ncl_tracers) = m;
        c_cl_tracers(ncl_tracers) = c_cf2cl2;
        cl_validity(ncl_tracers) = 2.0;
      }
      else if (fstreq(std::string(_c13), std::string("CFCl3     "))) {
        ncl_tracers = (ncl_tracers + 1);
        cl_tracers(ncl_tracers) = m;
        c_cl_tracers(ncl_tracers) = c_cfcl3;
        cl_validity(ncl_tracers) = 3.0;
      }
      else if (fstreq(std::string(_c13), std::string("Clx       ")) || fstreq(std::string(_c13), std::string("ClO       "))) {
        ncl_tracers = (ncl_tracers + 1);
        cl_tracers(ncl_tracers) = m;
        c_cl_tracers(ncl_tracers) = c_clo;
      }
      else if (fstreq(std::string(_c13), std::string("Cl        "))) {
        ncl_tracers = (ncl_tracers + 1);
        cl_tracers(ncl_tracers) = m;
        c_cl_tracers(ncl_tracers) = c_cl;
      }
      else if (fstreq(std::string(_c13), std::string("Cl2O2     "))) {
        ncl_tracers = (ncl_tracers + 1);
        cl_tracers(ncl_tracers) = m;
        c_cl_tracers(ncl_tracers) = c_cl2o2;
        cl_validity(ncl_tracers) = 2.0;
      }
      else if (fstreq(std::string(_c13), std::string("HCl       "))) {
        ncl_tracers = (ncl_tracers + 1);
        cl_tracers(ncl_tracers) = m;
        c_cl_tracers(ncl_tracers) = c_hcl;
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_hcl;
        do_not_change(nh_tracers) = true;
      }
      else if (fstreq(std::string(_c13), std::string("HOCl      "))) {
        ncl_tracers = (ncl_tracers + 1);
        cl_tracers(ncl_tracers) = m;
        c_cl_tracers(ncl_tracers) = c_hocl;
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_hocl;
        do_not_change(nh_tracers) = true;
      }
      else if (fstreq(std::string(_c13), std::string("OClO      "))) {
        ncl_tracers = (ncl_tracers + 1);
        cl_tracers(ncl_tracers) = m;
        c_cl_tracers(ncl_tracers) = c_oclo;
      }
      else if (fstreq(std::string(_c13), std::string("BrCl      "))) {
        ncl_tracers = (ncl_tracers + 1);
        cl_tracers(ncl_tracers) = m;
        c_cl_tracers(ncl_tracers) = c_brcl;
        contains_bromine(ncl_tracers) = true;
        nbr_tracers = (nbr_tracers + 1);
        br_tracers(nbr_tracers) = m;
        c_br_tracers(nbr_tracers) = c_brcl;
      }
      else if (fstreq(std::string(_c13), std::string("ClONO2    "))) {
        ncl_tracers = (ncl_tracers + 1);
        cl_tracers(ncl_tracers) = m;
        c_cl_tracers(ncl_tracers) = c_clono2;
      }
      else if (fstreq(std::string(_c13), std::string("CF2ClCFCl2"))) {
        ncl_tracers = (ncl_tracers + 1);
        cl_tracers(ncl_tracers) = m;
        c_cl_tracers(ncl_tracers) = c_cf2clcfcl2;
        cl_validity(ncl_tracers) = 3.0;
      }
      else if (fstreq(std::string(_c13), std::string("CHF2Cl    "))) {
        throw std::runtime_error("ukca_conserve: lines 268-274 not ported (not run in the BOMEX reference)");
      }
      else if (fstreq(std::string(_c13), std::string("MeCCl3    "))) {
        throw std::runtime_error("ukca_conserve: lines 276-283 not ported (not run in the BOMEX reference)");
      }
      else if (fstreq(std::string(_c13), std::string("CCl4      "))) {
        ncl_tracers = (ncl_tracers + 1);
        cl_tracers(ncl_tracers) = m;
        c_cl_tracers(ncl_tracers) = c_ccl4;
        cl_validity(ncl_tracers) = 4.0;
      }
      else if (fstreq(std::string(_c13), std::string("MeCl      "))) {
        throw std::runtime_error("ukca_conserve: lines 290-296 not ported (not run in the BOMEX reference)");
      }
      else if (fstreq(std::string(_c13), std::string("CF2ClBr   "))) {
        throw std::runtime_error("ukca_conserve: lines 298-304 not ported (not run in the BOMEX reference)");
      }
      else if (fstreq(std::string(_c13), std::string("Brx       ")) || fstreq(std::string(_c13), std::string("BrO       "))) {
        nbr_tracers = (nbr_tracers + 1);
        br_tracers(nbr_tracers) = m;
        c_br_tracers(nbr_tracers) = c_bro;
      }
      else if (fstreq(std::string(_c13), std::string("Br        "))) {
        nbr_tracers = (nbr_tracers + 1);
        br_tracers(nbr_tracers) = m;
        c_br_tracers(nbr_tracers) = c_br;
      }
      else if (fstreq(std::string(_c13), std::string("HOBr      "))) {
        nbr_tracers = (nbr_tracers + 1);
        br_tracers(nbr_tracers) = m;
        c_br_tracers(nbr_tracers) = c_hobr;
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_hobr;
        do_not_change(nh_tracers) = true;
      }
      else if (fstreq(std::string(_c13), std::string("BrONO2    "))) {
        nbr_tracers = (nbr_tracers + 1);
        br_tracers(nbr_tracers) = m;
        c_br_tracers(nbr_tracers) = c_brono2;
      }
      else if (fstreq(std::string(_c13), std::string("MeBr      "))) {
        nbr_tracers = (nbr_tracers + 1);
        br_tracers(nbr_tracers) = m;
        c_br_tracers(nbr_tracers) = c_mebr;
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_mebr;
        do_not_change(nh_tracers) = true;
      }
      else if (fstreq(std::string(_c13), std::string("HBr       "))) {
        nbr_tracers = (nbr_tracers + 1);
        br_tracers(nbr_tracers) = m;
        c_br_tracers(nbr_tracers) = c_hbr;
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_hbr;
        do_not_change(nh_tracers) = true;
      }
      else if (fstreq(std::string(_c13), std::string("CF3Br     "))) {
        nbr_tracers = (nbr_tracers + 1);
        br_tracers(nbr_tracers) = m;
        c_br_tracers(nbr_tracers) = c_cf3br;
      }
      else if (fstreq(std::string(_c13), std::string("CH2Br2    "))) {
        throw std::runtime_error("ukca_conserve: lines 347-355 not ported (not run in the BOMEX reference)");
      }
      else if (fstreq(std::string(_c13), std::string("TOTH      "))) {
        n_toth = m;
      }
      else if (fstreq(std::string(_c13), std::string("H2O       "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_h2o;
        h_validity(nh_tracers) = 2.0;
      }
      else if (fstreq(std::string(_c13), std::string("CH4       "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_ch4;
        h_validity(nh_tracers) = 4.0;
        do_not_change(nh_tracers) = true;
      }
      else if (fstreq(std::string(_c13), std::string("H2        "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_h2;
        h_validity(nh_tracers) = 2.0;
      }
      else if (fstreq(std::string(_c13), std::string("HO2NO2    "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_ho2no2;
        do_not_change(nh_tracers) = true;
      }
      else if (fstreq(std::string(_c13), std::string("HONO2     "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_hono2;
        do_not_change(nh_tracers) = true;
      }
      else if (fstreq(std::string(_c13), std::string("H2O2      "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_h2o2;
        h_validity(nh_tracers) = 2.0;
      }
      else if (fstreq(std::string(_c13), std::string("HCHO      "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_hcho;
        h_validity(nh_tracers) = 2.0;
      }
      else if (fstreq(std::string(_c13), std::string("MeOOH     "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_meooh;
        h_validity(nh_tracers) = 4.0;
      }
      else if (fstreq(std::string(_c13), std::string("HONO      "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_hono;
        do_not_change(nh_tracers) = true;
      }
      else if (fstreq(std::string(_c13), std::string("C2H6      "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_c2h6;
        h_validity(nh_tracers) = 6.0;
      }
      else if (fstreq(std::string(_c13), std::string("EtOOH     "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_etooh;
        h_validity(nh_tracers) = 6.0;
      }
      else if (fstreq(std::string(_c13), std::string("MeCHO     "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_mecho;
        h_validity(nh_tracers) = 4.0;
      }
      else if (fstreq(std::string(_c13), std::string("PAN       "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_pan;
        h_validity(nh_tracers) = 3.0;
        do_not_change(nh_tracers) = true;
      }
      else if (fstreq(std::string(_c13), std::string("C3H8      "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_c3h8;
        h_validity(nh_tracers) = 8.0;
      }
      else if (fstreq(std::string(_c13), std::string("n-PrOOH   ")) || fstreq(std::string(_c13), std::string("i-PrOOH   "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_prooh;
        h_validity(nh_tracers) = 8.0;
      }
      else if (fstreq(std::string(_c13), std::string("EtCHO     ")) || fstreq(std::string(_c13), std::string("Me2CO     "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_etcho;
        h_validity(nh_tracers) = 6.0;
      }
      else if (fstreq(std::string(_c13), std::string("MeCOCH2OOH"))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_mecoch2ooh;
        h_validity(nh_tracers) = 6.0;
      }
      else if (fstreq(std::string(_c13), std::string("PPAN      "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_ppan;
        h_validity(nh_tracers) = 5.0;
        do_not_change(nh_tracers) = true;
      }
      else if (fstreq(std::string(_c13), std::string("MeONO2    "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_meono2;
        h_validity(nh_tracers) = 3.0;
        do_not_change(nh_tracers) = true;
      }
      else if (fstreq(std::string(_c13), std::string("H         "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_h;
      }
      else if (fstreq(std::string(_c13), std::string("OH        "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_oh;
      }
      else if (fstreq(std::string(_c13), std::string("HO2       ")) || fstreq(std::string(_c13), std::string("HOx       "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_ho2;
      }
      else if (fstreq(std::string(_c13), std::string("MeOO      "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_meoo;
        h_validity(nh_tracers) = 3.0;
      }
      else if (fstreq(std::string(_c13), std::string("EtOO      "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_etoo;
        h_validity(nh_tracers) = 5.0;
      }
      else if (fstreq(std::string(_c13), std::string("i-PrOO    ")) || fstreq(std::string(_c13), std::string("n-PrOO    "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_proo;
        h_validity(nh_tracers) = 7.0;
      }
      else if (fstreq(std::string(_c13), std::string("EtCO3     "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_etco3;
        h_validity(nh_tracers) = 5.0;
      }
      else if (fstreq(std::string(_c13), std::string("MeCOCH2OO "))) {
        nh_tracers = (nh_tracers + 1);
        h_tracers(nh_tracers) = m;
        c_h_tracers(nh_tracers) = c_mecoch2oo;
        h_validity(nh_tracers) = 5.0;
      }
      else if (fstreq(std::string(_c13), std::string("Ox        ")) || fstreq(std::string(_c13), std::string("O3        "))) {
      }
      else if (fstreq(std::string(_c13), std::string("N2O       "))) {
        n_n2o = m;
      }
      else {
        if ((printstatus >= prstatus_oper)) {
          throw std::runtime_error("ukca_conserve: lines 501-504 not ported (not run in the BOMEX reference)");
        }
      }
      }
    } }
    firstcall = false;
  }
  if (direction) {
    if ((!total_br.allocated())) total_br = A3<double>(1, row_length, 1, rows, 1, model_levels);
    if ((!total_cl.allocated())) total_cl = A3<double>(1, row_length, 1, rows, 1, model_levels);
    for (int _i16 = total_br.lb(3); _i16 <= total_br.ub(3); ++_i16)
      for (int _i15 = total_br.lb(2); _i15 <= total_br.ub(2); ++_i15)
        for (int _i14 = total_br.lb(1); _i14 <= total_br.ub(1); ++_i14)
          total_br(_i14, _i15, _i16) = 0.0;
    for (int _i19 = total_cl.lb(3); _i19 <= total_cl.ub(3); ++_i19)
      for (int _i18 = total_cl.lb(2); _i18 <= total_cl.ub(2); ++_i18)
        for (int _i17 = total_cl.lb(1); _i17 <= total_cl.ub(1); ++_i17)
          total_cl(_i17, _i18, _i19) = 0.0;
    { const int _e20 = nbr_tracers;
    for (m = 1; m <= _e20; ++m) {
      for (int _i23 = total_br.lb(3); _i23 <= total_br.ub(3); ++_i23)
        for (int _i22 = total_br.lb(2); _i22 <= total_br.ub(2); ++_i22)
          for (int _i21 = total_br.lb(1); _i21 <= total_br.ub(1); ++_i21)
            total_br(_i21, _i22, _i23) = (total_br(_i21, _i22, _i23) + ((tracers((_i21 - (total_br.lb(1)) + (1)), (_i22 - (total_br.lb(2)) + (1)), (_i23 - (total_br.lb(3)) + (1)), br_tracers(m)) * br_validity(m)) / c_br_tracers(m)));
    } }
    { const int _e24 = ncl_tracers;
    for (m = 1; m <= _e24; ++m) {
      for (int _i27 = total_cl.lb(3); _i27 <= total_cl.ub(3); ++_i27)
        for (int _i26 = total_cl.lb(2); _i26 <= total_cl.ub(2); ++_i26)
          for (int _i25 = total_cl.lb(1); _i25 <= total_cl.ub(1); ++_i25)
            total_cl(_i25, _i26, _i27) = (total_cl(_i25, _i26, _i27) + ((tracers((_i25 - (total_cl.lb(1)) + (1)), (_i26 - (total_cl.lb(2)) + (1)), (_i27 - (total_cl.lb(3)) + (1)), cl_tracers(m)) * cl_validity(m)) / c_cl_tracers(m)));
    } }
    if ((ukca_config.l_ukca_h2o_feedback && ukca_config.l_ukca_conserve_h)) {
      throw std::runtime_error("ukca_conserve: lines 537-549 not ported (not run in the BOMEX reference)");
    }
  } else {
    if (((n_n2o > 0) && ((model_levels != 1)))) {
      for (int _i29 = 1; _i29 <= rows; ++_i29)
        for (int _i28 = 1; _i28 <= row_length; ++_i28)
          tracers(_i28, _i29, model_levels, n_n2o) = 0.0;
    }
    corrfac = A3<double>(1, row_length, 1, rows, 1, model_levels);
    if ((nbr_tracers > 0)) {
      for (int _i32 = corrfac.lb(3); _i32 <= corrfac.ub(3); ++_i32)
        for (int _i31 = corrfac.lb(2); _i31 <= corrfac.ub(2); ++_i31)
          for (int _i30 = corrfac.lb(1); _i30 <= corrfac.ub(1); ++_i30)
            corrfac(_i30, _i31, _i32) = 0.0;
      { const int _e33 = nbr_tracers;
      for (m = 1; m <= _e33; ++m) {
        for (int _i36 = corrfac.lb(3); _i36 <= corrfac.ub(3); ++_i36)
          for (int _i35 = corrfac.lb(2); _i35 <= corrfac.ub(2); ++_i35)
            for (int _i34 = corrfac.lb(1); _i34 <= corrfac.ub(1); ++_i34)
              corrfac(_i34, _i35, _i36) = (corrfac(_i34, _i35, _i36) + ((tracers((_i34 - (corrfac.lb(1)) + (1)), (_i35 - (corrfac.lb(2)) + (1)), (_i36 - (corrfac.lb(3)) + (1)), br_tracers(m)) * br_validity(m)) / c_br_tracers(m)));
      } }
      for (int _i39 = corrfac.lb(3); _i39 <= corrfac.ub(3); ++_i39)
        for (int _i38 = corrfac.lb(2); _i38 <= corrfac.ub(2); ++_i38)
          for (int _i37 = corrfac.lb(1); _i37 <= corrfac.ub(1); ++_i37)
            corrfac(_i37, _i38, _i39) = (total_br((_i37 - (corrfac.lb(1)) + (total_br.lb(1))), (_i38 - (corrfac.lb(2)) + (total_br.lb(2))), (_i39 - (corrfac.lb(3)) + (total_br.lb(3)))) / corrfac(_i37, _i38, _i39));
      { const int _e40 = nbr_tracers;
      for (m = 1; m <= _e40; ++m) {
        { const int _e41 = row_length;
        for (i = 1; i <= _e41; ++i) {
          { const int _e42 = rows;
          for (j = 1; j <= _e42; ++j) {
            { const int _e43 = model_levels;
            for (k = 2; k <= _e43; ++k) {
              if (((drain(i, j, k) + crain(i, j, k)) == 0.0)) {
                tracers(i, j, k, br_tracers(m)) = (tracers(i, j, k, br_tracers(m)) * corrfac(i, j, k));
              } else {
                corrfac(i, j, k) = 1.0;
              }
            } }
          } }
        } }
      } }
      if (((((([&]() { double _sum47 = std::numeric_limits<double>::infinity(); for (int _i44 = corrfac.lb(1); _i44 <= corrfac.ub(1); ++_i44) for (int _i45 = corrfac.lb(2); _i45 <= corrfac.ub(2); ++_i45) for (int _i46 = corrfac.lb(3); _i46 <= corrfac.ub(3); ++_i46)  _sum47 = fmin2(_sum47, (corrfac(_i44, _i45, _i46))); return _sum47; }() < 0.9)) || (([&]() { double _sum51 = -std::numeric_limits<double>::infinity(); for (int _i48 = corrfac.lb(1); _i48 <= corrfac.ub(1); ++_i48) for (int _i49 = corrfac.lb(2); _i49 <= corrfac.ub(2); ++_i49) for (int _i50 = corrfac.lb(3); _i50 <= corrfac.ub(3); ++_i50)  _sum51 = fmax2(_sum51, (corrfac(_i48, _i49, _i50))); return _sum51; }() > 1.1)))) && ((printstatus >= prstatus_normal)))) {
        throw std::runtime_error("ukca_conserve: lines 589-591 not ported (not run in the BOMEX reference)");
      }
    }
    if ((ncl_tracers > 0)) {
      for (int _i54 = corrfac.lb(3); _i54 <= corrfac.ub(3); ++_i54)
        for (int _i53 = corrfac.lb(2); _i53 <= corrfac.ub(2); ++_i53)
          for (int _i52 = corrfac.lb(1); _i52 <= corrfac.ub(1); ++_i52)
            corrfac(_i52, _i53, _i54) = 0.0;
      { const int _e55 = ncl_tracers;
      for (m = 1; m <= _e55; ++m) {
        if ((!(contains_bromine(m)))) {
          for (int _i58 = corrfac.lb(3); _i58 <= corrfac.ub(3); ++_i58)
            for (int _i57 = corrfac.lb(2); _i57 <= corrfac.ub(2); ++_i57)
              for (int _i56 = corrfac.lb(1); _i56 <= corrfac.ub(1); ++_i56)
                corrfac(_i56, _i57, _i58) = (corrfac(_i56, _i57, _i58) + ((tracers((_i56 - (corrfac.lb(1)) + (1)), (_i57 - (corrfac.lb(2)) + (1)), (_i58 - (corrfac.lb(3)) + (1)), cl_tracers(m)) * cl_validity(m)) / c_cl_tracers(m)));
        } else {
          for (int _i61 = total_cl.lb(3); _i61 <= total_cl.ub(3); ++_i61)
            for (int _i60 = total_cl.lb(2); _i60 <= total_cl.ub(2); ++_i60)
              for (int _i59 = total_cl.lb(1); _i59 <= total_cl.ub(1); ++_i59)
                total_cl(_i59, _i60, _i61) = (total_cl(_i59, _i60, _i61) - ((tracers((_i59 - (total_cl.lb(1)) + (1)), (_i60 - (total_cl.lb(2)) + (1)), (_i61 - (total_cl.lb(3)) + (1)), cl_tracers(m)) * cl_validity(m)) / c_cl_tracers(m)));
        }
      } }
      for (int _i64 = corrfac.lb(3); _i64 <= corrfac.ub(3); ++_i64)
        for (int _i63 = corrfac.lb(2); _i63 <= corrfac.ub(2); ++_i63)
          for (int _i62 = corrfac.lb(1); _i62 <= corrfac.ub(1); ++_i62)
            corrfac(_i62, _i63, _i64) = (total_cl((_i62 - (corrfac.lb(1)) + (total_cl.lb(1))), (_i63 - (corrfac.lb(2)) + (total_cl.lb(2))), (_i64 - (corrfac.lb(3)) + (total_cl.lb(3)))) / corrfac(_i62, _i63, _i64));
      { const int _e65 = ncl_tracers;
      for (m = 1; m <= _e65; ++m) {
        if ((!(contains_bromine(m)))) {
          { const int _e66 = row_length;
          for (i = 1; i <= _e66; ++i) {
            { const int _e67 = rows;
            for (j = 1; j <= _e67; ++j) {
              { const int _e68 = model_levels;
              for (k = 2; k <= _e68; ++k) {
                if (((crain(i, j, k) + drain(i, j, k)) == 0.0)) {
                  tracers(i, j, k, cl_tracers(m)) = (tracers(i, j, k, cl_tracers(m)) * corrfac(i, j, k));
                } else {
                  corrfac(i, j, k) = 1.0;
                }
              } }
            } }
          } }
        }
      } }
      if (((((([&]() { double _sum72 = std::numeric_limits<double>::infinity(); for (int _i69 = corrfac.lb(1); _i69 <= corrfac.ub(1); ++_i69) for (int _i70 = corrfac.lb(2); _i70 <= corrfac.ub(2); ++_i70) for (int _i71 = corrfac.lb(3); _i71 <= corrfac.ub(3); ++_i71)  _sum72 = fmin2(_sum72, (corrfac(_i69, _i70, _i71))); return _sum72; }() < 0.9)) || (([&]() { double _sum76 = -std::numeric_limits<double>::infinity(); for (int _i73 = corrfac.lb(1); _i73 <= corrfac.ub(1); ++_i73) for (int _i74 = corrfac.lb(2); _i74 <= corrfac.ub(2); ++_i74) for (int _i75 = corrfac.lb(3); _i75 <= corrfac.ub(3); ++_i75)  _sum76 = fmax2(_sum76, (corrfac(_i73, _i74, _i75))); return _sum76; }() > 1.1)))) && ((printstatus >= prstatus_normal)))) {
        throw std::runtime_error("ukca_conserve: lines 632-634 not ported (not run in the BOMEX reference)");
      }
    }
    if ((ukca_config.l_ukca_h2o_feedback && ukca_config.l_ukca_conserve_h)) {
      throw std::runtime_error("ukca_conserve: lines 639-669 not ported (not run in the BOMEX reference)");
    }
    if (total_br.allocated()) total_br = decltype(total_br)();
    if (total_cl.allocated()) total_cl = decltype(total_cl)();
    if (total_h.allocated()) total_h = decltype(total_h)();
    if (corrfac.allocated()) corrfac = decltype(corrfac)();
  }
  return;
}

}  // namespace lfric::physics::uk
