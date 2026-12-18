// ukca_calc_coag_kernel (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_calc_coag_kernel.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/gen/ukca_coag_coff_v.hpp"

namespace lfric::physics::uk {

// ukca_calc_coag_kernel (ukca_calc_coag_kernel.f90 lines 48-339)
void ukca_calc_coag_kernel(int nbox, double* kii_arr_p, double* kij_arr_p, double* drydp_p, double* dvol_p, double* wetdp_p, double* wvol_p, double* rhopar_p, double* mfpa_p, double* dvisc_p, double* t_p, int coag_on, int icoag) {
  using ukca_config_specification_mod::glomap_variables;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::mode_nuc_sol;
  using ukca_mode_setup::mode_cor_sol;
  using ukca_mode_setup::mode_ait_insol;
  using ukca_mode_setup::mode_cor_insol;
  using ukca_mode_setup::mode_sup_insol;
  V2<double> kii_arr{kii_arr_p, 1, (nbox), 1, (nmodes)};
  V3<double> kij_arr{kij_arr_p, 1, (nbox), 1, (nmodes), 1, (nmodes)};
  V2<double> drydp{drydp_p, 1, (nbox), 1, (nmodes)};
  V2<double> dvol{dvol_p, 1, (nbox), 1, (nmodes)};
  V2<double> wetdp{wetdp_p, 1, (nbox), 1, (nmodes)};
  V2<double> wvol{wvol_p, 1, (nbox), 1, (nmodes)};
  V2<double> rhopar{rhopar_p, 1, (nbox), 1, (nmodes)};
  V1<double> mfpa{mfpa_p, 1};
  V1<double> dvisc{dvisc_p, 1};
  V1<double> t{t_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_CALC_COAG_KERNEL";
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] V1<int> modesol;
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int jmode = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] A1<double> kii(1, nbox);
  [[maybe_unused]] A1<double> kij(1, nbox);
  [[maybe_unused]] A1<double> vpi(1, nbox);
  [[maybe_unused]] A1<double> rpi(1, nbox);
  [[maybe_unused]] A1<double> rhoi(1, nbox);
  [[maybe_unused]] A1<double> vpj(1, nbox);
  [[maybe_unused]] A1<double> rpj(1, nbox);
  [[maybe_unused]] A1<double> rhoj(1, nbox);
  [[maybe_unused]] A1<lg> mask1(1, nbox);
  [[maybe_unused]] A1<lg> mask2(1, nbox);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  mode = glomap_variables.mode.view();
  modesol = glomap_variables.modesol.view();
  for (int _i1 = 1; _i1 <= nbox; ++_i1)
    mask1(_i1) = true;
  for (int _i2 = 1; _i2 <= nbox; ++_i2)
    mask2(_i2) = true;
  { const int _e3 = nmodes;
  for (imode = 1; imode <= _e3; ++imode) {
    { const int _e4 = nbox;
    for (jl = 1; jl <= _e4; ++jl) {
      kii_arr(jl, imode) = 0.0;
    } }
  } }
  { const int _e5 = nmodes;
  for (jmode = 1; jmode <= _e5; ++jmode) {
    { const int _e6 = nmodes;
    for (imode = 1; imode <= _e6; ++imode) {
      { const int _e7 = nbox;
      for (jl = 1; jl <= _e7; ++jl) {
        kij_arr(jl, imode, jmode) = 0.0;
      } }
    } }
  } }
  { const int _e8 = mode_cor_sol;
  for (imode = mode_nuc_sol; imode <= _e8; ++imode) {
    if (mode(imode)) {
      for (int _i9 = 1; _i9 <= nbox; ++_i9)
        vpi(_i9) = wvol(_i9, imode);
      for (int _i10 = 1; _i10 <= nbox; ++_i10)
        rpi(_i10) = (wetdp(_i10, imode) / 2.0);
      for (int _i11 = 1; _i11 <= nbox; ++_i11)
        rhoi(_i11) = rhopar(_i11, imode);
      ukca_coag_coff_v(nbox, ptr(mask1), ptr(rpi), ptr(rpi), ptr(vpi), ptr(vpi), ptr(rhoi), ptr(rhoi), ptr(mfpa), ptr(dvisc), ptr(t), ptr(kii), coag_on, icoag);
      for (int _i12 = 1; _i12 <= nbox; ++_i12)
        kii_arr(_i12, imode) = kii(_i12);
      { const int _e13 = mode_cor_sol;
      for (jmode = ((imode + 1)); jmode <= _e13; ++jmode) {
        if (mode(jmode)) {
          for (int _i14 = 1; _i14 <= nbox; ++_i14)
            vpj(_i14) = wvol(_i14, jmode);
          for (int _i15 = 1; _i15 <= nbox; ++_i15)
            rpj(_i15) = (wetdp(_i15, jmode) / 2.0);
          for (int _i16 = 1; _i16 <= nbox; ++_i16)
            rhoj(_i16) = rhopar(_i16, jmode);
          ukca_coag_coff_v(nbox, ptr(mask2), ptr(rpi), ptr(rpj), ptr(vpi), ptr(vpj), ptr(rhoi), ptr(rhoj), ptr(mfpa), ptr(dvisc), ptr(t), ptr(kij), coag_on, icoag);
          for (int _i17 = 1; _i17 <= nbox; ++_i17)
            kij_arr(_i17, imode, jmode) = kij(_i17);
        }
      } }
      { const int _e18 = mode_sup_insol;
      for (jmode = ((imode + 4)); jmode <= _e18; ++jmode) {
        if (mode(jmode)) {
          if ((modesol(jmode) == 1)) {
            for (int _i19 = 1; _i19 <= nbox; ++_i19)
              rpj(_i19) = (wetdp(_i19, jmode) / 2.0);
            for (int _i20 = 1; _i20 <= nbox; ++_i20)
              vpj(_i20) = wvol(_i20, jmode);
          } else {
            for (int _i21 = 1; _i21 <= nbox; ++_i21)
              rpj(_i21) = (drydp(_i21, jmode) / 2.0);
            for (int _i22 = 1; _i22 <= nbox; ++_i22)
              vpj(_i22) = dvol(_i22, jmode);
          }
          for (int _i23 = 1; _i23 <= nbox; ++_i23)
            rhoj(_i23) = rhopar(_i23, jmode);
          ukca_coag_coff_v(nbox, ptr(mask2), ptr(rpi), ptr(rpj), ptr(vpi), ptr(vpj), ptr(rhoi), ptr(rhoj), ptr(mfpa), ptr(dvisc), ptr(t), ptr(kij), coag_on, icoag);
          for (int _i24 = 1; _i24 <= nbox; ++_i24)
            kij_arr(_i24, imode, jmode) = kij(_i24);
        }
      } }
    }
  } }
  { const int _e25 = mode_sup_insol;
  for (imode = mode_ait_insol; imode <= _e25; ++imode) {
    if (mode(imode)) {
      for (int _i26 = 1; _i26 <= nbox; ++_i26)
        vpi(_i26) = wvol(_i26, imode);
      for (int _i27 = 1; _i27 <= nbox; ++_i27)
        rpi(_i27) = (wetdp(_i27, imode) / 2.0);
      for (int _i28 = 1; _i28 <= nbox; ++_i28)
        rhoi(_i28) = rhopar(_i28, imode);
      ukca_coag_coff_v(nbox, ptr(mask1), ptr(rpi), ptr(rpi), ptr(vpi), ptr(vpi), ptr(rhoi), ptr(rhoi), ptr(mfpa), ptr(dvisc), ptr(t), ptr(kii), coag_on, icoag);
      for (int _i29 = 1; _i29 <= nbox; ++_i29)
        kii_arr(_i29, imode) = kii(_i29);
      if ((imode < mode_cor_insol)) {
        { const int _e30 = mode_cor_sol;
        for (jmode = ((imode - 2)); jmode <= _e30; ++jmode) {
          if (mode(jmode)) {
            for (int _i31 = 1; _i31 <= nbox; ++_i31)
              vpj(_i31) = wvol(_i31, jmode);
            for (int _i32 = 1; _i32 <= nbox; ++_i32)
              rpj(_i32) = (wetdp(_i32, jmode) / 2.0);
            for (int _i33 = 1; _i33 <= nbox; ++_i33)
              rhoj(_i33) = rhopar(_i33, jmode);
            ukca_coag_coff_v(nbox, ptr(mask2), ptr(rpi), ptr(rpj), ptr(vpi), ptr(vpj), ptr(rhoi), ptr(rhoj), ptr(mfpa), ptr(dvisc), ptr(t), ptr(kij), coag_on, icoag);
            for (int _i34 = 1; _i34 <= nbox; ++_i34)
              kij_arr(_i34, imode, jmode) = kij(_i34);
          }
        } }
      }
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
