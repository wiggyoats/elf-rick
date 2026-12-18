// ukca_emiss_mode_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_emiss_mode_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_missing_data_mod.hpp"

namespace lfric::physics::uk {

// ukca_def_mode_emiss (ukca_emiss_mode_mod.f90 lines 141-436)
void ukca_def_mode_emiss(std::string tracer_name, lg* lmode_emiss_p, int& icp, double* mode_frac_out_p, double* mode_diam_out_p, double* mode_stdev_out_p, lg* lwarn_mismatch_p) {
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::cp_bc;
  using ukca_mode_setup::cp_oc;
  using ukca_mode_setup::cp_su;
  using ukca_mode_setup::cp_mp;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::glomap_variables;
  using ukca_config_specification_mod::i_suss_4mode;
  using ukca_config_specification_mod::i_sussbcoc_5mode;
  using ukca_config_specification_mod::i_sussbcoc_4mode;
  using ukca_config_specification_mod::i_sussbcocso_5mode;
  using ukca_config_specification_mod::i_sussbcocso_4mode;
  using ukca_config_specification_mod::i_du_2mode;
  using ukca_config_specification_mod::i_sussbcocdu_7mode;
  using ukca_config_specification_mod::i_sussbcocntnh_5mode_7cpt;
  using ukca_config_specification_mod::i_solinsol_6mode;
  using ukca_config_specification_mod::i_sussbcocduntnh_8mode_8cpt;
  using ukca_config_specification_mod::i_sussbcocdump_8mode;
  using ukca_missing_data_mod::rmdi;
  V1<lg> lmode_emiss{lmode_emiss_p, 1};
  V1<double> mode_frac_out{mode_frac_out_p, 1};
  V1<double> mode_diam_out{mode_diam_out_p, 1};
  V1<double> mode_stdev_out{mode_stdev_out_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_DEF_MODE_EMISS";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<double> fracbcem;
  [[maybe_unused]] V1<double> fracocem;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] A1<double> mode_frac(1, nmodes);
  [[maybe_unused]] A1<double> mode_diam(1, nmodes);
  [[maybe_unused]] A1<double> mode_stdev(1, nmodes);
  [[maybe_unused]] lg lwarn_mismatch_local = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_emfile_bcoc_bf = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_emfile_bcoc_bm = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_emfile_bcoc_ff = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_emfile_mp_fragment = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_emfile_mp_fibre = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int iso2ems = uninit_value<int>();
  [[maybe_unused]] int jmode = uninit_value<int>();
  [[maybe_unused]] int this_cp_oc = uninit_value<int>();
  [[maybe_unused]] int this_cp_bc = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage;
  [[maybe_unused]] int ierror = uninit_value<int>();
  component = glomap_variables.component.view();
  fracbcem = glomap_variables.fracbcem.view();
  fracocem = glomap_variables.fracocem.view();
  mode = glomap_variables.mode.view();
  ncp = &glomap_variables.ncp;
  for (int _i1 = 1; _i1 <= nmodes; ++_i1)
    mode_frac(_i1) = (-1.0);
  for (int _i2 = 1; _i2 <= nmodes; ++_i2)
    mode_diam(_i2) = (-1.0);
  for (int _i3 = 1; _i3 <= nmodes; ++_i3)
    mode_stdev(_i3) = (-1.0);
  icp = 0;
  if ((lwarn_mismatch_p != nullptr)) {
    lwarn_mismatch_local = (*lwarn_mismatch_p);
  } else {
    lwarn_mismatch_local = false;
  }
  if ((glomap_config.i_mode_setup == i_suss_4mode)) iso2ems = 1;
  if ((glomap_config.i_mode_setup == i_sussbcoc_5mode)) iso2ems = 3;
  if ((glomap_config.i_mode_setup == i_sussbcoc_4mode)) iso2ems = 3;
  if ((glomap_config.i_mode_setup == i_sussbcocso_5mode)) iso2ems = 3;
  if ((glomap_config.i_mode_setup == i_sussbcocso_4mode)) iso2ems = 3;
  if ((glomap_config.i_mode_setup == i_du_2mode)) iso2ems = 3;
  if ((glomap_config.i_mode_setup == i_sussbcocdu_7mode)) iso2ems = 3;
  if ((glomap_config.i_mode_setup == i_sussbcocntnh_5mode_7cpt)) iso2ems = 3;
  if ((glomap_config.i_mode_setup == i_solinsol_6mode)) iso2ems = 3;
  if ((glomap_config.i_mode_setup == i_sussbcocduntnh_8mode_8cpt)) iso2ems = 3;
  if ((glomap_config.i_mode_setup == i_sussbcocdump_8mode)) iso2ems = 3;
  l_emfile_bcoc_bf = false;
  l_emfile_bcoc_bm = false;
  l_emfile_bcoc_ff = false;
  l_emfile_mp_fragment = false;
  l_emfile_mp_fibre = false;
  if ((glomap_config.i_mode_setup == i_solinsol_6mode)) {
    this_cp_bc = cp_su;
    this_cp_oc = cp_su;
  } else {
    this_cp_bc = cp_bc;
    this_cp_oc = cp_oc;
  }
  { const auto _c4 = iso2ems;
  if (_c4 == 3) {
    { const auto _c5 = ftrim(std::string(tracer_name));
    if (fstreq(std::string(_c5), std::string("BC_biofuel")) || fstreq(std::string(_c5), std::string("OM_biofuel"))) {
      l_emfile_bcoc_bf = true;
      for (int _i6 = 1; _i6 <= nmodes; ++_i6)
        mode_diam(_i6) = 150.0;
      for (int _i7 = 1; _i7 <= nmodes; ++_i7)
        mode_stdev(_i7) = 1.59;
    }
    else if (fstreq(std::string(_c5), std::string("BC_biomass")) || fstreq(std::string(_c5), std::string("OM_biomass"))) {
      l_emfile_bcoc_bm = true;
      for (int _i8 = 1; _i8 <= nmodes; ++_i8)
        mode_diam(_i8) = 150.0;
      for (int _i9 = 1; _i9 <= nmodes; ++_i9)
        mode_stdev(_i9) = 1.59;
    }
    else if (fstreq(std::string(_c5), std::string("BC_fossil")) || fstreq(std::string(_c5), std::string("OM_fossil"))) {
      l_emfile_bcoc_ff = true;
      for (int _i10 = 1; _i10 <= nmodes; ++_i10)
        mode_diam(_i10) = 60.0;
      for (int _i11 = 1; _i11 <= nmodes; ++_i11)
        mode_stdev(_i11) = 1.59;
    }
    else if (fstreq(std::string(_c5), std::string("SO2_low")) || fstreq(std::string(_c5), std::string("SO2_high"))) {
      icp = cp_su;
      mode_frac((1 + 0)) = 0.0;
      mode_frac((1 + 1)) = 0.0;
      mode_frac((1 + 2)) = 0.5;
      mode_frac((1 + 3)) = 0.5;
      mode_frac((1 + 4)) = 0.0;
      mode_frac((1 + 5)) = 0.0;
      mode_frac((1 + 6)) = 0.0;
      mode_frac((1 + 7)) = 0.0;
      mode_diam((1 + 0)) = rmdi;
      mode_diam((1 + 1)) = rmdi;
      mode_diam((1 + 2)) = 150.0;
      mode_diam((1 + 3)) = 1500.0;
      mode_diam((1 + 4)) = rmdi;
      mode_diam((1 + 5)) = rmdi;
      mode_diam((1 + 6)) = rmdi;
      mode_diam((1 + 7)) = rmdi;
      mode_stdev((1 + 0)) = rmdi;
      mode_stdev((1 + 1)) = rmdi;
      mode_stdev((1 + 2)) = 1.59;
      mode_stdev((1 + 3)) = 2.0;
      mode_stdev((1 + 4)) = rmdi;
      mode_stdev((1 + 5)) = rmdi;
      mode_stdev((1 + 6)) = rmdi;
      mode_stdev((1 + 7)) = rmdi;
    }
    else if (fstreq(std::string(_c5), std::string("SO2_nat"))) {
      icp = cp_su;
      mode_frac((1 + 0)) = 0.0;
      mode_frac((1 + 1)) = 0.5;
      mode_frac((1 + 2)) = 0.5;
      mode_frac((1 + 3)) = 0.0;
      mode_frac((1 + 4)) = 0.0;
      mode_frac((1 + 5)) = 0.0;
      mode_frac((1 + 6)) = 0.0;
      mode_frac((1 + 7)) = 0.0;
      mode_diam((1 + 0)) = rmdi;
      mode_diam((1 + 1)) = 60.0;
      mode_diam((1 + 2)) = 150.0;
      mode_diam((1 + 3)) = rmdi;
      mode_diam((1 + 4)) = rmdi;
      mode_diam((1 + 5)) = rmdi;
      mode_diam((1 + 6)) = rmdi;
      mode_diam((1 + 7)) = rmdi;
      mode_stdev((1 + 0)) = rmdi;
      mode_stdev((1 + 1)) = 1.59;
      mode_stdev((1 + 2)) = 1.59;
      mode_stdev((1 + 3)) = rmdi;
      mode_stdev((1 + 4)) = rmdi;
      mode_stdev((1 + 5)) = rmdi;
      mode_stdev((1 + 6)) = rmdi;
      mode_stdev((1 + 7)) = rmdi;
    }
    else if (fstreq(std::string(_c5), std::string("PMOC"))) {
      icp = this_cp_oc;
      if ((glomap_config.i_mode_setup == 11)) {
        mode_frac((1 + 0)) = 0.0;
        mode_frac((1 + 1)) = 1.00;
        mode_frac((1 + 2)) = 0.0;
        mode_frac((1 + 3)) = 0.0;
        mode_frac((1 + 4)) = 0.00;
        mode_frac((1 + 5)) = 0.0;
        mode_frac((1 + 6)) = 0.0;
        mode_frac((1 + 7)) = 0.0;
      } else {
        mode_frac((1 + 0)) = 0.0;
        mode_frac((1 + 1)) = 0.25;
        mode_frac((1 + 2)) = 0.0;
        mode_frac((1 + 3)) = 0.0;
        mode_frac((1 + 4)) = 0.75;
        mode_frac((1 + 5)) = 0.0;
        mode_frac((1 + 6)) = 0.0;
        mode_frac((1 + 7)) = 0.0;
      }
      for (int _i20 = 1; _i20 <= nmodes; ++_i20)
        mode_diam(_i20) = 160.0;
      for (int _i21 = 1; _i21 <= nmodes; ++_i21)
        mode_stdev(_i21) = 2.0;
    }
    else if (fstreq(std::string(_c5), std::string("MP_frgmnts"))) {
      icp = cp_mp;
      l_emfile_mp_fragment = true;
      mode_frac((1 + 0)) = 0.0;
      mode_frac((1 + 1)) = 0.0;
      mode_frac((1 + 2)) = 0.0;
      mode_frac((1 + 3)) = 0.0;
      mode_frac((1 + 4)) = 0.00000009;
      mode_frac((1 + 5)) = 0.00001308;
      mode_frac((1 + 6)) = 0.00059630;
      mode_frac((1 + 7)) = 0.99939053;
      mode_diam((1 + 0)) = rmdi;
      mode_diam((1 + 1)) = rmdi;
      mode_diam((1 + 2)) = rmdi;
      mode_diam((1 + 3)) = rmdi;
      mode_diam((1 + 4)) = 16.0;
      mode_diam((1 + 5)) = 158.0;
      mode_diam((1 + 6)) = 1118.0;
      mode_diam((1 + 7)) = 25000.0;
      mode_stdev((1 + 0)) = rmdi;
      mode_stdev((1 + 1)) = rmdi;
      mode_stdev((1 + 2)) = rmdi;
      mode_stdev((1 + 3)) = rmdi;
      mode_stdev((1 + 4)) = 1.59;
      mode_stdev((1 + 5)) = 1.59;
      mode_stdev((1 + 6)) = 1.59;
      mode_stdev((1 + 7)) = 1.8;
    }
    else if (fstreq(std::string(_c5), std::string("MP_fibres"))) {
      icp = cp_mp;
      l_emfile_mp_fibre = true;
      mode_frac((1 + 0)) = 0.0;
      mode_frac((1 + 1)) = 0.0;
      mode_frac((1 + 2)) = 0.0;
      mode_frac((1 + 3)) = 0.0;
      mode_frac((1 + 4)) = 0.0;
      mode_frac((1 + 5)) = 0.0;
      mode_frac((1 + 6)) = 0.000229;
      mode_frac((1 + 7)) = 0.999771;
      mode_diam((1 + 0)) = rmdi;
      mode_diam((1 + 1)) = rmdi;
      mode_diam((1 + 2)) = rmdi;
      mode_diam((1 + 3)) = rmdi;
      mode_diam((1 + 4)) = rmdi;
      mode_diam((1 + 5)) = rmdi;
      mode_diam((1 + 6)) = 1118.0;
      mode_diam((1 + 7)) = 13427.0;
      mode_stdev((1 + 0)) = rmdi;
      mode_stdev((1 + 1)) = rmdi;
      mode_stdev((1 + 2)) = rmdi;
      mode_stdev((1 + 3)) = rmdi;
      mode_stdev((1 + 4)) = rmdi;
      mode_stdev((1 + 5)) = rmdi;
      mode_stdev((1 + 6)) = 1.59;
      mode_stdev((1 + 7)) = 1.8;
    }
    else {
      cmessage = (std::string("No emission information coded for ") + std::string(ftrim(std::string(tracer_name))));
      throw std::runtime_error("ukca_def_mode_emiss: error exit (ereport)");
    }
    }
  }
  else {
    cmessage = "This value of iso2ems has not been tested with new emissions";
    throw std::runtime_error("ukca_def_mode_emiss: error exit (ereport)");
  }
  }
  { const auto _c28 = fsubstr(tracer_name, 1, 3);
  if (fstreq(std::string(_c28), std::string("OM_"))) {
    icp = this_cp_oc;
    for (int _i29 = 1; _i29 <= nmodes; ++_i29)
      mode_frac(_i29) = fracocem((_i29 - (1) + (fracocem.lb(1))));
  }
  else if (fstreq(std::string(_c28), std::string("BC_"))) {
    icp = this_cp_bc;
    for (int _i30 = 1; _i30 <= nmodes; ++_i30)
      mode_frac(_i30) = fracbcem((_i30 - (1) + (fracbcem.lb(1))));
  }
  }
  if ((([&]() { for (int _i31 = 1; _i31 <= nmodes; ++_i31) if (!((mode_frac(_i31) < 0.0))) return false; return true; }() || [&]() { for (int _i32 = 1; _i32 <= nmodes; ++_i32) if (!((mode_diam(_i32) < 0.0))) return false; return true; }()) || [&]() { for (int _i33 = 1; _i33 <= nmodes; ++_i33) if (!((mode_stdev(_i33) < 0.0))) return false; return true; }())) {
    throw std::runtime_error("ukca_def_mode_emiss: lines 377-378 not ported (not run in the BOMEX reference)");
  }
  for (int _i34 = 1; _i34 <= nmodes; ++_i34)
    lmode_emiss(_i34) = (((mode((_i34 - (1) + (mode.lb(1)))) && component((_i34 - (1) + (component.lb(1))), icp)) && ((mode_frac(_i34) > 0.0))));
  if (((((((((((icp == cp_su) && (!glomap_config.l_ukca_primsu))) || (((icp == this_cp_bc) && (!glomap_config.l_ukca_primbcoc)))) || (((icp == this_cp_oc) && (!glomap_config.l_ukca_primbcoc)))) || ((l_emfile_bcoc_bf && (!glomap_config.l_bcoc_bf)))) || ((l_emfile_bcoc_bm && (!glomap_config.l_bcoc_bm)))) || ((l_emfile_bcoc_ff && (!glomap_config.l_bcoc_ff)))) || ((l_emfile_mp_fragment && (!glomap_config.l_ukca_mp_fragment)))) || ((l_emfile_mp_fibre && (!glomap_config.l_ukca_mp_fibre))))) {
    throw std::runtime_error("ukca_def_mode_emiss: lines 400-407 not ported (not run in the BOMEX reference)");
  }
  if (lwarn_mismatch_local) {
    throw std::runtime_error("ukca_def_mode_emiss: lines 413-426 not ported (not run in the BOMEX reference)");
  }
  if ((mode_frac_out_p != nullptr)) {
    for (int _i35 = 1; _i35 <= nmodes; ++_i35)
      mode_frac_out(_i35) = mode_frac(_i35);
  }
  if ((mode_diam_out_p != nullptr)) {
    for (int _i36 = 1; _i36 <= nmodes; ++_i36)
      mode_diam_out(_i36) = mode_diam(_i36);
  }
  if ((mode_stdev_out_p != nullptr)) {
    for (int _i37 = 1; _i37 <= nmodes; ++_i37)
      mode_stdev_out(_i37) = mode_stdev(_i37);
  }
  return;
}

}  // namespace lfric::physics::uk
