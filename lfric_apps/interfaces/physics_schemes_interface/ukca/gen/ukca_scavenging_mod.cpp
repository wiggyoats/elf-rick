// ukca_scavenging_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "interfaces/physics_schemes_interface/ukca/gen/ukca_scavenging_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "ukca/modules/ukca_config_specification_mod.hpp"
#include "ukca/modules/ukca_mode_setup.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/ukca_nmspec_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/umprintmgr.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/ukca_scavenging_mod.hpp"
#include "science/physics_schemes/um/modules/ukca_option_mod.hpp"
#include "ukca/modules/um_parcore.hpp"
#include "ukca/gen/umprintmgr.hpp"
#include "ukca/gen/ukca_mode_tracer_maps_mod.hpp"

namespace lfric::physics::uk {

// ukca_plume_scav (ukca_scavenging_mod.f90 lines 237-381)
void ukca_plume_scav(int ntra, int npnts, double* trapkp1_p, double* xpkp1_p, double* prekp1_p, double* flxkp1_p) {
  using ukca_config_specification_mod::glomap_variables;
  using ukca_mode_setup::mode_names;
  using ukca_nmspec_mod::nm_spec_active;
  const auto& gg = planet_constants_mod::g;
  using umprintmgr::ummessage;
  using cv_run_mod::i_convection_vn;
  using cv_run_mod::i_convection_vn_6a;
  using cv_run_mod::i_convection_vn_5a;
  using cv_run_mod::i_cv_comorph;
  using ukca_scavenging_mod::precip_lim;
  using ukca_scavenging_mod::tracer_info;
  V2<double> trapkp1{trapkp1_p, 1, (npnts), 1, (ntra)};
  V1<double> xpkp1{xpkp1_p, 1};
  V1<double> prekp1{prekp1_p, 1};
  V1<double> flxkp1{flxkp1_p, 1};
  const std::string routinename = "UKCA_PLUME_SCAV";
  [[maybe_unused]] int ktra = uninit_value<int>();
  [[maybe_unused]] A2<double> traprekp1(1, npnts, 1, ntra);
  [[maybe_unused]] A2<double> removal(1, npnts, 1, ntra);
  [[maybe_unused]] A2<double> trapkp1_old(1, npnts, 1, ntra);
  [[maybe_unused]] int* topmode = nullptr;
  [[maybe_unused]] int ifirst_ukca = uninit_value<int>();
  [[maybe_unused]] int ilast_ukca = uninit_value<int>();
  [[maybe_unused]] int iukca = uninit_value<int>();
  [[maybe_unused]] int icode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  topmode = &glomap_variables.topmode;
  for (int _i2 = 1; _i2 <= ntra; ++_i2)
    for (int _i1 = 1; _i1 <= npnts; ++_i1)
      traprekp1(_i1, _i2) = 0.0;
  for (int _i4 = 1; _i4 <= ntra; ++_i4)
    for (int _i3 = 1; _i3 <= npnts; ++_i3)
      removal(_i3, _i4) = 0.0;
  if ([&]() { for (int _i5 = 1; _i5 <= npnts; ++_i5) if ((prekp1(_i5) > precip_lim)) return true; return false; }()) {
    { const auto _c6 = i_convection_vn;
    if (_c6 == i_convection_vn_6a || _c6 == i_cv_comorph) {
      ukca_calc_aqueous_6a(npnts, ntra, (*topmode), ptr(trapkp1), &xpkp1(1), &prekp1(1), &flxkp1(1), &traprekp1(1, 1));
    }
    else if (_c6 == i_convection_vn_5a) {
      throw std::runtime_error("ukca_plume_scav: lines 318-321 not ported (not run in the BOMEX reference)");
    }
    else {
      cmessage = " Plume scavenging is not supported for this convection version";
      icode = 1;
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
      throw std::runtime_error("ukca_plume_scav: error exit (ereport)");
    }
    }
  }
  ifirst_ukca = tracer_info.i_ukca_first;
  ilast_ukca = tracer_info.i_ukca_last;
  if ([&]() { for (int _i7 = 1; _i7 <= npnts; ++_i7) if ((prekp1(_i7) > precip_lim)) return true; return false; }()) {
    { const int _e8 = ilast_ukca;
    for (ktra = ifirst_ukca; ktra <= _e8; ++ktra) {
      iukca = ((ktra - ifirst_ukca) + 1);
      if ([&]() { for (int _i9 = 1; _i9 <= (*topmode); ++_i9) if ((fstreq(std::string(mode_names(_i9)), std::string(fsubstr(nm_spec_active(iukca), 1, 7))))) return true; return false; }()) {
        for (int _i10 = 1; _i10 <= npnts; ++_i10)
          if (((traprekp1(_i10, ktra) > 1.0e-30))) removal(_i10, ktra) = (((traprekp1(_i10, ktra) * prekp1(_i10)) * gg) / flxkp1(_i10));
        for (int _i11 = 1; _i11 <= npnts; ++_i11)
          if (((traprekp1(_i11, ktra) > 1.0e-30))) trapkp1_old(_i11, ktra) = trapkp1(_i11, ktra);
        for (int _i12 = 1; _i12 <= npnts; ++_i12)
          if (((traprekp1(_i12, ktra) > 1.0e-30))) trapkp1(_i12, ktra) = (trapkp1(_i12, ktra) - removal(_i12, ktra));
        std::vector<char> _mask13(std::size_t(((npnts) - (1) + 1)));
        for (int _i14 = 1; _i14 <= npnts; ++_i14)
          _mask13[std::size_t((_i14 - (1)))] = ((trapkp1(_i14, ktra) < 0.0));
        for (int _i15 = 1; _i15 <= npnts; ++_i15)
          if (_mask13[std::size_t((_i15 - (1)))]) trapkp1(_i15, ktra) = 0.0;
        for (int _i16 = 1; _i16 <= npnts; ++_i16)
          if (_mask13[std::size_t((_i16 - (1)))]) removal(_i16, ktra) = trapkp1_old(_i16, ktra);
      }
    } }
  }
  return;
}

// ukca_mode_scavcoeff (ukca_scavenging_mod.f90 lines 670-732)
void ukca_mode_scavcoeff() {
  using umprintmgr::ummessage;
  using ukca_option_mod::mode_aitsol_cvscav;
  using ukca_option_mod::i_mode_nucscav;
  using ukca_scavenging_mod::rscavn;
  using ukca_scavenging_mod::rscavm;
  const lg l_convective = true;
  const std::string routinename = "UKCA_MODE_SCAVCOEFF";
  [[maybe_unused]] int icode = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage;
  { const auto _c1 = i_mode_nucscav;
  if (_c1 == 1 || _c1 == 3) {
    if (l_convective) {
      rscavn((1 + 0)) = 0.00;
      rscavn((1 + 1)) = mode_aitsol_cvscav;
      rscavn((1 + 2)) = 1.00;
      rscavn((1 + 3)) = 1.00;
      rscavn((1 + 4)) = 0.00;
      rscavn((1 + 5)) = 0.00;
      rscavn((1 + 6)) = 0.00;
      rscavn((1 + 7)) = 0.00;
      rscavm((1 + 0)) = 0.00;
      rscavm((1 + 1)) = mode_aitsol_cvscav;
      rscavm((1 + 2)) = 1.00;
      rscavm((1 + 3)) = 1.00;
      rscavm((1 + 4)) = 0.00;
      rscavm((1 + 5)) = 0.00;
      rscavm((1 + 6)) = 0.00;
      rscavm((1 + 7)) = 0.00;
    } else {
      rscavn((1 + 0)) = 0.00;
      rscavn((1 + 1)) = 0.00;
      rscavn((1 + 2)) = 1.00;
      rscavn((1 + 3)) = 1.00;
      rscavn((1 + 4)) = 0.00;
      rscavn((1 + 5)) = 0.00;
      rscavn((1 + 6)) = 0.00;
      rscavn((1 + 7)) = 0.00;
      for (int _i5 = 1; _i5 <= (8); ++_i5)
        rscavm(_i5) = rscavn(_i5);
    }
  }
  else if (_c1 == 2) {
    if (l_convective) {
      rscavn((1 + 0)) = 0.20;
      rscavn((1 + 1)) = 0.60;
      rscavn((1 + 2)) = 0.99;
      rscavn((1 + 3)) = 0.99;
      rscavn((1 + 4)) = 0.20;
      rscavn((1 + 5)) = 0.40;
      rscavn((1 + 6)) = 0.40;
      rscavn((1 + 7)) = 0.40;
    } else {
      rscavn((1 + 0)) = 0.10;
      rscavn((1 + 1)) = 0.25;
      rscavn((1 + 2)) = 0.85;
      rscavn((1 + 3)) = 0.99;
      rscavn((1 + 4)) = 0.20;
      rscavn((1 + 5)) = 0.40;
      rscavn((1 + 6)) = 0.40;
      rscavn((1 + 7)) = 0.40;
    }
    for (int _i8 = 1; _i8 <= (8); ++_i8)
      rscavm(_i8) = rscavn(_i8);
  }
  else {
    cmessage = "i_mode_nucscav out of range";
    icode = 1;
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
    throw std::runtime_error("ukca_mode_scavcoeff: error exit (ereport)");
  }
  }
}

// ukca_set_conv_indices (ukca_scavenging_mod.f90 lines 92-233)
void ukca_set_conv_indices() {
  using ukca_config_specification_mod::glomap_variables;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::mode_names;
  using ukca_mode_setup::cp_su;
  using ukca_mode_setup::cp_cl;
  using ukca_mode_setup::cp_bc;
  using ukca_mode_setup::cp_oc;
  using ukca_mode_setup::cp_du;
  using ukca_mode_setup::cp_so;
  using ukca_mode_setup::cp_nh4;
  using ukca_mode_setup::cp_no3;
  using ukca_mode_setup::cp_nn;
  using ukca_mode_setup::cp_mp;
  using ukca_nmspec_mod::nm_spec_active;
  using um_parcore::mype;
  using umprintmgr::ummessage;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_diag;
  using ukca_scavenging_mod::nmr_index_um;
  using ukca_scavenging_mod::mmr_index_um;
  const std::string routinename = "UKCA_SET_CONV_INDICES";
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icode = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ncp = &glomap_variables.ncp;
  if ((!mmr_index_um.allocated())) {
    mmr_index_um = A2<int>(1, nmodes, 1, (*ncp));
    for (int _i2 = mmr_index_um.lb(2); _i2 <= mmr_index_um.ub(2); ++_i2)
      for (int _i1 = mmr_index_um.lb(1); _i1 <= mmr_index_um.ub(1); ++_i1)
        mmr_index_um(_i1, _i2) = (-1);
  }
  if ((!nmr_index_um.allocated())) {
    nmr_index_um = A1<int>(1, nmodes);
    for (int _i3 = nmr_index_um.lb(1); _i3 <= nmr_index_um.ub(1); ++_i3)
      nmr_index_um(_i3) = 0;
  }
  { const int _e4 = nm_spec_active.size();
  for (i = 1; i <= _e4; ++i) {
    if ([&]() { for (int _i5 = 1; _i5 <= (8); ++_i5) if ((fstreq(std::string(mode_names(_i5)), std::string(fsubstr(nm_spec_active(i), 1, 7))))) return true; return false; }()) {
      imode = arrayloc(mode_names.view(), std::string(fsubstr(nm_spec_active(i), 1, 7)));
      { const auto _c6 = fsubstr(nm_spec_active(i), 9, 10);
      if (fstreq(std::string(_c6), std::string("N "))) {
        icp = 0;
      }
      else if (fstreq(std::string(_c6), std::string("SU"))) {
        icp = cp_su;
      }
      else if (fstreq(std::string(_c6), std::string("SS"))) {
        icp = cp_cl;
      }
      else if (fstreq(std::string(_c6), std::string("BC"))) {
        icp = cp_bc;
      }
      else if (fstreq(std::string(_c6), std::string("OM"))) {
        icp = cp_oc;
      }
      else if (fstreq(std::string(_c6), std::string("DU"))) {
        icp = cp_du;
      }
      else if (fstreq(std::string(_c6), std::string("SO"))) {
        icp = cp_so;
      }
      else if (fstreq(std::string(_c6), std::string("NH"))) {
        icp = cp_nh4;
      }
      else if (fstreq(std::string(_c6), std::string("NT"))) {
        icp = cp_no3;
      }
      else if (fstreq(std::string(_c6), std::string("NN"))) {
        icp = cp_nn;
      }
      else if (fstreq(std::string(_c6), std::string("MP"))) {
        icp = cp_mp;
      }
      else {
        icode = 1;
        cmessage = " Unknown component in case statement";
        umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
        throw std::runtime_error("ukca_set_conv_indices: error exit (ereport)");
      }
      }
      if ((icp == 0)) {
        nmr_index_um(imode) = i;
      } else if ((icp > 0)) {
        mmr_index_um(imode, icp) = i;
      }
    }
  } }
  if (((printstatus >= prstatus_diag) && (mype == 0))) {
    throw std::runtime_error("ukca_set_conv_indices: lines 212-217 not ported (not run in the BOMEX reference)");
  }
  if (((printstatus >= prstatus_diag) && (mype == 0))) {
    throw std::runtime_error("ukca_set_conv_indices: lines 221-228 not ported (not run in the BOMEX reference)");
  }
}

// ukca_calc_aqueous_6a (ukca_scavenging_mod.f90 lines 516-667)
void ukca_calc_aqueous_6a(int npnts, int ntra, int topmode, double* trapkp1_p, double* xpkp1_p, double* prekp1_p, double* flxkp1_p, double* aqueous_p) {
  using ukca_config_specification_mod::glomap_variables;
  const auto& gg = planet_constants_mod::g;
  using ukca_scavenging_mod::precip_lim;
  using ukca_scavenging_mod::tracer_info;
  using ukca_scavenging_mod::nmr_index_um;
  using ukca_scavenging_mod::mmr_index_um;
  using ukca_scavenging_mod::rscavn;
  using ukca_scavenging_mod::rscavm;
  V2<double> trapkp1{trapkp1_p, 1, (npnts), 1, (ntra)};
  V1<double> xpkp1{xpkp1_p, 1};
  V1<double> prekp1{prekp1_p, 1};
  V1<double> flxkp1{flxkp1_p, 1};
  V2<double> aqueous{aqueous_p, 1, (npnts), 1, (ntra)};
  const double qcl_min = 1e-15;
  const double trc_min = 1e-20;
  const std::string routinename = "UKCA_CALC_AQUEOUS_6A";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] A1<double> qcl(1, npnts);
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int ifirst_ukca = uninit_value<int>();
  [[maybe_unused]] int ilast_ukca = uninit_value<int>();
  [[maybe_unused]] int icode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] A1<lg> todo(1, npnts);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  component = glomap_variables.component.view();
  mode = glomap_variables.mode.view();
  ncp = &glomap_variables.ncp;
  for (int _i2 = 1; _i2 <= ntra; ++_i2)
    for (int _i1 = 1; _i1 <= npnts; ++_i1)
      aqueous(_i1, _i2) = 0.0;
  for (int _i3 = 1; _i3 <= npnts; ++_i3)
    if ((((prekp1(_i3) > precip_lim) && (flxkp1(_i3) > precip_lim)))) qcl(_i3) = (xpkp1(_i3) + ((prekp1(_i3) * gg) / flxkp1(_i3)));
  for (int _i4 = 1; _i4 <= npnts; ++_i4)
    if ((((prekp1(_i4) > precip_lim) && (flxkp1(_i4) > precip_lim)))) todo(_i4) = true;
  for (int _i5 = 1; _i5 <= npnts; ++_i5)
    if (!(((prekp1(_i5) > precip_lim) && (flxkp1(_i5) > precip_lim)))) todo(_i5) = false;
  for (int _i6 = 1; _i6 <= npnts; ++_i6)
    if (!(((prekp1(_i6) > precip_lim) && (flxkp1(_i6) > precip_lim)))) qcl(_i6) = 0.0;
  ifirst_ukca = tracer_info.i_ukca_first;
  ilast_ukca = tracer_info.i_ukca_last;
  { const int _e7 = topmode;
  for (imode = 1; imode <= _e7; ++imode) {
    if (mode(imode)) {
      if ((nmr_index_um(imode) > 0)) {
        j = ((nmr_index_um(imode) + ifirst_ukca) - 1);
        if (((j < ifirst_ukca) || (j > ilast_ukca))) {
          throw std::runtime_error("ukca_calc_aqueous_6a: lines 620-630 not ported (not run in the BOMEX reference)");
        }
        for (int _i8 = 1; _i8 <= npnts; ++_i8)
          if ((((todo(_i8) && (trapkp1(_i8, j) > trc_min)) && (qcl(_i8) > qcl_min)))) aqueous(_i8, j) = ((rscavn(imode) * trapkp1(_i8, j)) / qcl(_i8));
        { const int _e9 = (*ncp);
        for (icp = 1; icp <= _e9; ++icp) {
          if (component(imode, icp)) {
            if ((mmr_index_um(imode, icp) > 0)) {
              j = ((mmr_index_um(imode, icp) + ifirst_ukca) - 1);
              if (((j < ifirst_ukca) || (j > ilast_ukca))) {
                throw std::runtime_error("ukca_calc_aqueous_6a: lines 641-652 not ported (not run in the BOMEX reference)");
              }
              for (int _i10 = 1; _i10 <= npnts; ++_i10)
                if ((((todo(_i10) && (trapkp1(_i10, j) > trc_min)) && (qcl(_i10) > qcl_min)))) aqueous(_i10, j) = ((rscavm(imode) * trapkp1(_i10, j)) / qcl(_i10));
            }
          }
        } }
      }
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
