// ukca_mode_check_artefacts_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_mode_check_artefacts_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_mode_check_artefacts_mod.hpp"

namespace lfric::physics::uk {

// ukca_mode_check_artefacts (ukca_mode_check_artefacts_mod.f90 lines 69-352)
void ukca_mode_check_artefacts(int verbose, int nbox, double* nd_p, double* md_p, double* mdt_p, double* sm_p, double* aird_p, double mm_da, double dtc, double* mdtfixflag_p, double* mdtfixsink_p) {
  using ukca_config_specification_mod::glomap_variables;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::mode_nuc_sol;
  using ukca_mode_setup::mode_ait_sol;
  using ukca_mode_setup::mode_acc_sol;
  using ukca_mode_setup::mode_cor_sol;
  using ukca_mode_setup::mode_ait_insol;
  using ukca_mode_setup::mode_acc_insol;
  using ukca_mode_setup::mode_cor_insol;
  using ukca_mode_setup::mode_sup_insol;
  using ukca_mode_check_artefacts_mod::mdtmin_par;
  V2<double> nd{nd_p, 1, (nbox), 1, (nmodes)};
  V3<double> md{md_p, 1, (nbox), 1, (nmodes), 1, (glomap_variables.ncp)};
  V2<double> mdt{mdt_p, 1, (nbox), 1, (nmodes)};
  V1<double> sm{sm_p, 1};
  V1<double> aird{aird_p, 1};
  V2<double> mdtfixflag{mdtfixflag_p, 1, (nbox), 1, (nmodes)};
  V2<double> mdtfixsink{mdtfixsink_p, 1, (nbox), 1, (nmodes)};
  const std::string routinename = "UKCA_MODE_CHECK_ARTEFACTS";
  const int zhook_in = 0;
  const int zhook_out = 1;
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V2<double> mfrac_0;
  [[maybe_unused]] V1<double> mhi;
  [[maybe_unused]] V1<double> mlo;
  [[maybe_unused]] V1<double> mmid;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] A2<int> nbadmdt(1, nbox, 1, nmodes);
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] A1<double> fac(1, nbox);
  [[maybe_unused]] double mdtmin = uninit_value<double>();
  [[maybe_unused]] double mdtmax = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  component = glomap_variables.component.view();
  mfrac_0 = glomap_variables.mfrac_0.view();
  mhi = glomap_variables.mhi.view();
  mlo = glomap_variables.mlo.view();
  mmid = glomap_variables.mmid.view();
  mode = glomap_variables.mode.view();
  ncp = &glomap_variables.ncp;
  if ((verbose > 1)) {
    throw std::runtime_error("ukca_mode_check_artefacts: lines 167-181 not ported (not run in the BOMEX reference)");
  }
  { const int _e1 = nmodes;
  for (imode = 1; imode <= _e1; ++imode) {
    if (mode(imode)) {
      if ((((((imode == mode_nuc_sol)) || ((imode == mode_ait_sol))) || ((imode == mode_acc_sol))) || ((imode == mode_cor_sol)))) {
        mdtmin = (mlo(imode) * 0.001);
      }
      if ((imode == mode_ait_insol)) mdtmin = (mlo(imode) * 0.001);
      if ((imode == mode_acc_insol)) mdtmin = (mlo(1) * 0.001);
      if ((imode == mode_cor_insol)) mdtmin = (mlo(imode) * 0.001);
      if ((imode == mode_sup_insol)) mdtmin = (mlo(imode) * 0.001);
      mdtmax = (mhi(imode) * 1000.0);
      if ((mdtmin < mdtmin_par)) mdtmin = mdtmin_par;
      { const int _e2 = (*ncp);
      for (icp = 1; icp <= _e2; ++icp) {
        if (component(imode, icp)) {
          for (int _i3 = 1; _i3 <= nbox; ++_i3)
            if (((mdt(_i3, imode) < mdtmin))) md(_i3, imode, icp) = (mmid(imode) * mfrac_0(imode, icp));
          for (int _i4 = 1; _i4 <= nbox; ++_i4)
            if (((mdt(_i4, imode) > mdtmax))) md(_i4, imode, icp) = (mmid(imode) * mfrac_0(imode, icp));
        }
      } }
      for (int _i5 = 1; _i5 <= nbox; ++_i5)
        nbadmdt(_i5, imode) = 0;
      for (int _i6 = 1; _i6 <= nbox; ++_i6)
        mdtfixflag(_i6, imode) = 0.0;
      for (int _i7 = 1; _i7 <= nbox; ++_i7)
        mdtfixsink(_i7, imode) = 0.0;
      for (int _i8 = 1; _i8 <= nbox; ++_i8)
        fac(_i8) = (sm(_i8) / aird(_i8));
      for (int _i9 = 1; _i9 <= nbox; ++_i9)
        if (((mdt(_i9, imode) < mdtmin))) nbadmdt(_i9, imode) = 1;
      for (int _i10 = 1; _i10 <= nbox; ++_i10)
        if (((mdt(_i10, imode) < mdtmin))) mdtfixflag(_i10, imode) = 100.0;
      for (int _i11 = 1; _i11 <= nbox; ++_i11)
        if (((mdt(_i11, imode) < mdtmin))) mdtfixsink(_i11, imode) = ((((nd(_i11, imode) * mdt(_i11, imode)) * fac(_i11)) / mm_da) / dtc);
      if ((([&]() { int _sum13 = 0; for (int _i12 = 1; _i12 <= nbox; ++_i12)  _sum13 += (nbadmdt(_i12, imode)); return _sum13; }() > 0) && (verbose > 0))) {
      }
      for (int _i14 = 1; _i14 <= nbox; ++_i14)
        if (((mdt(_i14, imode) > mdtmax))) nbadmdt(_i14, imode) = 1;
      for (int _i15 = 1; _i15 <= nbox; ++_i15)
        if (((mdt(_i15, imode) > mdtmax))) mdtfixflag(_i15, imode) = 100.0;
      for (int _i16 = 1; _i16 <= nbox; ++_i16)
        if (((mdt(_i16, imode) > mdtmax))) mdtfixsink(_i16, imode) = ((((nd(_i16, imode) * mdt(_i16, imode)) * fac(_i16)) / mm_da) / dtc);
      if ((([&]() { int _sum18 = 0; for (int _i17 = 1; _i17 <= nbox; ++_i17)  _sum18 += (nbadmdt(_i17, imode)); return _sum18; }() > 0) && (verbose > 0))) {
      }
      std::vector<char> _mask19(std::size_t(((nbox) - (1) + 1)));
      for (int _i20 = 1; _i20 <= nbox; ++_i20)
        _mask19[std::size_t((_i20 - (1)))] = ((mdt(_i20, imode) < mdtmin));
      for (int _i21 = 1; _i21 <= nbox; ++_i21)
        if (_mask19[std::size_t((_i21 - (1)))]) nd(_i21, imode) = 0.0;
      for (int _i22 = 1; _i22 <= nbox; ++_i22)
        if (_mask19[std::size_t((_i22 - (1)))]) mdt(_i22, imode) = mmid(imode);
      std::vector<char> _mask23(std::size_t(((nbox) - (1) + 1)));
      for (int _i24 = 1; _i24 <= nbox; ++_i24)
        _mask23[std::size_t((_i24 - (1)))] = ((mdt(_i24, imode) > mdtmax));
      for (int _i25 = 1; _i25 <= nbox; ++_i25)
        if (_mask23[std::size_t((_i25 - (1)))]) nd(_i25, imode) = 0.0;
      for (int _i26 = 1; _i26 <= nbox; ++_i26)
        if (_mask23[std::size_t((_i26 - (1)))]) mdt(_i26, imode) = mmid(imode);
    }
  } }
  if ((verbose > 1)) {
    throw std::runtime_error("ukca_mode_check_artefacts: lines 313-327 not ported (not run in the BOMEX reference)");
  }
  if ((verbose > 1)) {
    throw std::runtime_error("ukca_mode_check_artefacts: lines 333-347 not ported (not run in the BOMEX reference)");
  }
  return;
}

// ukca_mode_check_mdt (ukca_mode_check_artefacts_mod.f90 lines 356-508)
void ukca_mode_check_mdt(int nbox, int imode, double* mdt_p, double* md_p, double* nd_p, lg* mask1_p) {
  using ukca_config_specification_mod::glomap_variables;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::mode_nuc_sol;
  using ukca_mode_setup::mode_ait_sol;
  using ukca_mode_setup::mode_acc_sol;
  using ukca_mode_setup::mode_cor_sol;
  using ukca_mode_setup::mode_ait_insol;
  using ukca_mode_setup::mode_acc_insol;
  using ukca_mode_setup::mode_cor_insol;
  using ukca_mode_setup::mode_sup_insol;
  using ukca_mode_check_artefacts_mod::mdtmin_par;
  V2<double> mdt{mdt_p, 1, (nbox), 1, (nmodes)};
  V3<double> md{md_p, 1, (nbox), 1, (nmodes), 1, (glomap_variables.ncp)};
  V2<double> nd{nd_p, 1, (nbox), 1, (nmodes)};
  V1<lg> mask1{mask1_p, 1};
  const std::string routinename = "UKCA_MODE_CHECK_MDT";
  const int zhook_in = 0;
  const int zhook_out = 1;
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V2<double> mfrac_0;
  [[maybe_unused]] V1<double> mhi;
  [[maybe_unused]] V1<double> mlo;
  [[maybe_unused]] V1<double> mmid;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] double mdtmin = uninit_value<double>();
  [[maybe_unused]] double mdtmax = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  component = glomap_variables.component.view();
  mfrac_0 = glomap_variables.mfrac_0.view();
  mhi = glomap_variables.mhi.view();
  mlo = glomap_variables.mlo.view();
  mmid = glomap_variables.mmid.view();
  ncp = &glomap_variables.ncp;
  if ((((((imode == mode_nuc_sol)) || ((imode == mode_ait_sol))) || ((imode == mode_acc_sol))) || ((imode == mode_cor_sol)))) {
    mdtmin = (mlo(imode) * 0.001);
  }
  if ((imode == mode_ait_insol)) mdtmin = (mlo(imode) * 0.001);
  if ((imode == mode_acc_insol)) mdtmin = (mlo(1) * 0.001);
  if ((imode == mode_cor_insol)) mdtmin = (mlo(imode) * 0.001);
  if ((imode == mode_sup_insol)) mdtmin = (mlo(imode) * 0.001);
  mdtmax = (mhi(imode) * 1000.0);
  if ((mdtmin < mdtmin_par)) mdtmin = mdtmin_par;
  std::vector<char> _mask1(std::size_t(((nbox) - (1) + 1)));
  for (int _i2 = 1; _i2 <= nbox; ++_i2)
    _mask1[std::size_t((_i2 - (1)))] = ((mask1(_i2) && ((mdt(_i2, imode) < mdtmin))));
  for (int _i3 = 1; _i3 <= nbox; ++_i3)
    if (_mask1[std::size_t((_i3 - (1)))]) nd(_i3, imode) = 0.0;
  for (int _i4 = 1; _i4 <= nbox; ++_i4)
    if (_mask1[std::size_t((_i4 - (1)))]) mask1(_i4) = false;
  std::vector<char> _mask5(std::size_t(((nbox) - (1) + 1)));
  for (int _i6 = 1; _i6 <= nbox; ++_i6)
    _mask5[std::size_t((_i6 - (1)))] = ((mask1(_i6) && ((mdt(_i6, imode) > mdtmax))));
  for (int _i7 = 1; _i7 <= nbox; ++_i7)
    if (_mask5[std::size_t((_i7 - (1)))]) nd(_i7, imode) = 0.0;
  for (int _i8 = 1; _i8 <= nbox; ++_i8)
    if (_mask5[std::size_t((_i8 - (1)))]) mask1(_i8) = false;
  { const int _e9 = (*ncp);
  for (icp = 1; icp <= _e9; ++icp) {
    if (component(imode, icp)) {
      for (int _i10 = 1; _i10 <= nbox; ++_i10)
        if (((mdt(_i10, imode) < mdtmin))) md(_i10, imode, icp) = (mmid(imode) * mfrac_0(imode, icp));
      for (int _i11 = 1; _i11 <= nbox; ++_i11)
        if (((mdt(_i11, imode) > mdtmax))) md(_i11, imode, icp) = (mmid(imode) * mfrac_0(imode, icp));
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
