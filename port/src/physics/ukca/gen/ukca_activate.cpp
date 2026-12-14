// ukca_activate (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_activate.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/ukca_d1_defs.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/ukca/modules/glomap_clim_option_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/modules/ukca_mode_tracer_maps_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_drydiam_field_mod.hpp"
#include "physics/ukca/modules/ukca_missing_data_mod.hpp"
#include "physics/ukca/modules/ukca_activate_mod.hpp"
#include "physics/ukca/gen/ukca_activ_mod.hpp"
#include "physics/ukca/gen/ukca_abdulrazzak_ghan.hpp"

namespace lfric::physics::uk {

// ukca_activate (ukca_activate.f90 lines 89-808)
void ukca_activate(int row_length, int rows, int model_levels, int bl_levels, int kbdim, int n_mode_tracers, int n_mode_diags, int nwbins, double* p_theta_levels_p, double* t_theta_levels_p, double* q_p, double* qsvp_p, double* bl_tke_p, double* vertvel_p, double* liq_cloud_frac_p, double* cloud_liq_water_p, double* cdncflag_p, double* n_activ_sum_p, double* cdncwt_p, double* mode_tracers_p, double* mode_diags_p, glomap_variables_type& glomap_variables_local) {
  using ukca_config_constants_mod::boltzmann;
  using ukca_d1_defs::l_ukca_mode_diags;
  const auto& rgas = planet_constants_mod::r;
  using glomap_clim_option_mod::i_gc_activation_arg;
  using glomap_clim_option_mod::i_glomap_clim_activation_scheme;
  using ukca_mode_setup::nmodes;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::i_ukca_activation_arg;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_oper;
  using umprintmgr::prstatus_diag;
  V3<double> p_theta_levels{p_theta_levels_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> t_theta_levels{t_theta_levels_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> q{q_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> qsvp{qsvp_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> bl_tke{bl_tke_p, 1, (row_length), 1, (rows), 1, ((bl_levels - 1))};
  V3<double> vertvel{vertvel_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> liq_cloud_frac{liq_cloud_frac_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> cloud_liq_water{cloud_liq_water_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> cdncflag{cdncflag_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> n_activ_sum{n_activ_sum_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> cdncwt{cdncwt_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V4<double> mode_tracers{mode_tracers_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (n_mode_tracers)};
  V4<double> mode_diags{mode_diags_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (n_mode_diags)};
  const int nsfix = 19;
  const int ccnlev = 1;
  const double skewness = 0.0;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_ACTIVATE";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] int* topmode = nullptr;
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int isfix = uninit_value<int>();
  [[maybe_unused]] int icode = uninit_value<int>();
  static lg first = true;
  [[maybe_unused]] A2<double> ztm1(1, kbdim, 1, model_levels);
  [[maybe_unused]] A2<double> zapm1(1, kbdim, 1, model_levels);
  [[maybe_unused]] A2<double> zrho(1, kbdim, 1, model_levels);
  [[maybe_unused]] A2<double> zaird(1, kbdim, 1, model_levels);
  [[maybe_unused]] A2<double> zqm1(1, kbdim, 1, model_levels);
  [[maybe_unused]] A2<double> zesw(1, kbdim, 1, model_levels);
  [[maybe_unused]] A2<double> zsmax(1, kbdim, 1, model_levels);
  [[maybe_unused]] A2<double> zcdncact(1, kbdim, 1, model_levels);
  [[maybe_unused]] A3<double> zcdncactm(1, kbdim, 1, model_levels, 1, nmodes);
  [[maybe_unused]] A3<double> zrdry(1, kbdim, 1, model_levels, 1, nmodes);
  [[maybe_unused]] A3<double> zn(1, kbdim, 1, model_levels, 1, nmodes);
  [[maybe_unused]] A4<double> zxtm1(1, kbdim, 1, model_levels, 1, nmodes, 1, glomap_variables_local.ncp);
  [[maybe_unused]] A2<double> zsigmaw(1, kbdim, 1, model_levels);
  [[maybe_unused]] A2<double> zvervel_min(1, kbdim, 1, model_levels);
  [[maybe_unused]] A2<double> zvervel_max(1, kbdim, 1, model_levels);
  [[maybe_unused]] A3<double> zwarr(1, kbdim, 1, model_levels, 1, nwbins);
  [[maybe_unused]] A3<double> zwpdf(1, kbdim, 1, model_levels, 1, nwbins);
  [[maybe_unused]] A3<double> zwbin(1, kbdim, 1, model_levels, 1, nwbins);
  [[maybe_unused]] A2<double> zwchar(1, kbdim, 1, model_levels);
  [[maybe_unused]] A2<double> zwbar(1, kbdim, 1, model_levels);
  [[maybe_unused]] A2<double> zwalpha(1, kbdim, 1, model_levels);
  [[maybe_unused]] A4<double> n_activated(1, row_length, 1, rows, 1, model_levels, 1, nmodes);
  [[maybe_unused]] A3<double> smaxpc(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] A3<double> wchar(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] A3<double> sigw(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] A3<int> cldflag(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] A3<double> cldbase(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] A3<double> smaxflag(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] A3<double> wcharflag(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] A3<double> sigwflag(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] A3<double> tkeflag(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] A3<double> zrho_3d(1, row_length, 1, rows, 1, model_levels);
  static A1<double> zsfix = mk1<double>(1, {0.0002, 0.0004, 0.0006, 0.0008, 0.001, 0.0016, 0.002, 0.0023, 0.003, 0.0033, 0.0038, 0.004, 0.005, 0.006, 0.0075, 0.008, 0.0085, 0.01, 0.012});
  [[maybe_unused]] A2<double> zccn(1, kbdim, 1, nsfix);
  [[maybe_unused]] A3<double> n_ccn(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] double aird_fac = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage;
  component = glomap_variables_local.component.view();
  mode = glomap_variables_local.mode.view();
  ncp = &glomap_variables_local.ncp;
  topmode = &glomap_variables_local.topmode;
  icode = 0;
  if ((first && (printstatus >= prstatus_oper))) {
    throw std::runtime_error("ukca_activate: lines 354-359 not ported (not run in the BOMEX reference)");
  }
  { const int _e1 = model_levels;
  for (k = 1; k <= _e1; ++k) {
    { std::vector<double> _rs5; int _n6 = 0;
      for (int _i4 = 1; _i4 <= rows; ++_i4)
        for (int _i3 = 1; _i3 <= row_length; ++_i3)
          _rs5.push_back(t_theta_levels(_i3, _i4, k));
      for (int _i2 = 1; _i2 <= kbdim; ++_i2)
        ztm1(_i2, k) = _rs5[std::size_t(_n6++)];
    }
    { std::vector<double> _rs10; int _n11 = 0;
      for (int _i9 = 1; _i9 <= rows; ++_i9)
        for (int _i8 = 1; _i8 <= row_length; ++_i8)
          _rs10.push_back(p_theta_levels(_i8, _i9, k));
      for (int _i7 = 1; _i7 <= kbdim; ++_i7)
        zapm1(_i7, k) = _rs10[std::size_t(_n11++)];
    }
    for (int _i12 = 1; _i12 <= kbdim; ++_i12)
      zrho(_i12, k) = (zapm1(_i12, k) / ((ztm1(_i12, k) * rgas)));
    for (int _i13 = 1; _i13 <= kbdim; ++_i13)
      zaird(_i13, k) = (zapm1(_i13, k) / ((ztm1(_i13, k) * boltzmann)));
    { std::vector<double> _rs17; int _n18 = 0;
      for (int _i16 = 1; _i16 <= kbdim; ++_i16)
        _rs17.push_back(zrho(_i16, k));
      for (int _i15 = 1; _i15 <= rows; ++_i15)
        for (int _i14 = 1; _i14 <= row_length; ++_i14)
          zrho_3d(_i14, _i15, k) = _rs17[std::size_t(_n18++)];
    }
    { std::vector<double> _rs22; int _n23 = 0;
      for (int _i21 = 1; _i21 <= rows; ++_i21)
        for (int _i20 = 1; _i20 <= row_length; ++_i20)
          _rs22.push_back(q(_i20, _i21, k));
      for (int _i19 = 1; _i19 <= kbdim; ++_i19)
        zqm1(_i19, k) = _rs22[std::size_t(_n23++)];
    }
    { std::vector<double> _rs27; int _n28 = 0;
      for (int _i26 = 1; _i26 <= rows; ++_i26)
        for (int _i25 = 1; _i25 <= row_length; ++_i25)
          _rs27.push_back(qsvp(_i25, _i26, k));
      for (int _i24 = 1; _i24 <= kbdim; ++_i24)
        zesw(_i24, k) = _rs27[std::size_t(_n28++)];
    }
  } }
  if ((glomap_config.i_ukca_activation_scheme == i_ukca_activation_arg)) {
    ukca_activate_calc_zn_zxtm1(row_length, rows, model_levels, kbdim, n_mode_tracers, ptr(mode_tracers), ptr(zaird), (*ncp), ptr(mode), (*topmode), ptr(component), ptr(zn), ptr(zxtm1));
    ukca_activate_calc_zrdry(row_length, rows, model_levels, kbdim, ptr(mode), (*topmode), ptr(zrdry));
    ukca_activate_calc_updraft_velocity(row_length, rows, model_levels, bl_levels, ptr(bl_tke), ptr(sigw));
  } else if ((i_glomap_clim_activation_scheme == i_gc_activation_arg)) {
    throw std::runtime_error("ukca_activate: lines 411-438 not ported (not run in the BOMEX reference)");
  } else {
    throw std::runtime_error("ukca_activate: lines 441-455 not ported (not run in the BOMEX reference)");
  }
  { const int _e29 = model_levels;
  for (k = 1; k <= _e29; ++k) {
    { std::vector<double> _rs33; int _n34 = 0;
      for (int _i32 = 1; _i32 <= rows; ++_i32)
        for (int _i31 = 1; _i31 <= row_length; ++_i31)
          _rs33.push_back(sigw(_i31, _i32, k));
      for (int _i30 = 1; _i30 <= kbdim; ++_i30)
        zsigmaw(_i30, k) = _rs33[std::size_t(_n34++)];
    }
    { std::vector<double> _rs38; int _n39 = 0;
      for (int _i37 = 1; _i37 <= rows; ++_i37)
        for (int _i36 = 1; _i36 <= row_length; ++_i36)
          _rs38.push_back(vertvel(_i36, _i37, k));
      for (int _i35 = 1; _i35 <= kbdim; ++_i35)
        zwbar(_i35, k) = _rs38[std::size_t(_n39++)];
    }
  } }
  if (glomap_config.l_fix_ukca_activate_pdf) {
    { const int _e40 = model_levels;
    for (k = 1; k <= _e40; ++k) {
      { const int _e41 = kbdim;
      for (j = 1; j <= _e41; ++j) {
        zvervel_min(j, k) = fmax2(0.0, (zwbar(j, k) - (2.0 * zsigmaw(j, k))));
        zvervel_max(j, k) = fmax2((4.0 * zsigmaw(j, k)), (zwbar(j, k) + (2.0 * zsigmaw(j, k))));
      } }
    } }
  } else {
    for (int _i43 = 1; _i43 <= model_levels; ++_i43)
      for (int _i42 = 1; _i42 <= kbdim; ++_i42)
        zvervel_min(_i42, _i43) = 0.0;
    for (int _i45 = 1; _i45 <= model_levels; ++_i45)
      for (int _i44 = 1; _i44 <= kbdim; ++_i44)
        zvervel_max(_i44, _i45) = (4.0 * zsigmaw(_i44, _i45));
  }
  for (int _i47 = 1; _i47 <= model_levels; ++_i47)
    for (int _i46 = 1; _i46 <= kbdim; ++_i46)
      zwalpha(_i46, _i47) = skewness;
  if ((nwbins > 1)) {
    activmklin(kbdim, model_levels, nwbins, ptr(zvervel_min), ptr(zvervel_max), ptr(zwbin), ptr(zwarr));
    activmkskew(kbdim, model_levels, nwbins, ptr(zwarr), &zsigmaw(1, 1), &zwbar(1, 1), &zwalpha(1, 1), ptr(zwpdf));
  } else if ((nwbins == 1)) {
    for (int _i50 = 1; _i50 <= nwbins; ++_i50)
      for (int _i49 = 1; _i49 <= model_levels; ++_i49)
        for (int _i48 = 1; _i48 <= kbdim; ++_i48)
          zwbin(_i48, _i49, _i50) = 1.0;
    for (int _i53 = 1; _i53 <= nwbins; ++_i53)
      for (int _i52 = 1; _i52 <= model_levels; ++_i52)
        for (int _i51 = 1; _i51 <= kbdim; ++_i51)
          zwpdf(_i51, _i52, _i53) = 1.0;
    for (int _i55 = 1; _i55 <= model_levels; ++_i55)
      for (int _i54 = 1; _i54 <= kbdim; ++_i54)
        zwarr(_i54, _i55, 1) = zvervel_max(_i54, _i55);
  } else {
    throw std::runtime_error("ukca_activate: lines 496-501 not ported (not run in the BOMEX reference)");
  }
  for (int _i58 = 1; _i58 <= nmodes; ++_i58)
    for (int _i57 = 1; _i57 <= model_levels; ++_i57)
      for (int _i56 = 1; _i56 <= kbdim; ++_i56)
        zcdncactm(_i56, _i57, _i58) = 0.0e0;
  for (int _i60 = 1; _i60 <= model_levels; ++_i60)
    for (int _i59 = 1; _i59 <= kbdim; ++_i59)
      zcdncact(_i59, _i60) = 0.0e0;
  for (int _i63 = 1; _i63 <= model_levels; ++_i63)
    for (int _i62 = 1; _i62 <= rows; ++_i62)
      for (int _i61 = 1; _i61 <= row_length; ++_i61)
        n_activ_sum(_i61, _i62, _i63) = 0.0e0;
  for (int _i67 = 1; _i67 <= nmodes; ++_i67)
    for (int _i66 = 1; _i66 <= model_levels; ++_i66)
      for (int _i65 = 1; _i65 <= rows; ++_i65)
        for (int _i64 = 1; _i64 <= row_length; ++_i64)
          n_activated(_i64, _i65, _i66, _i67) = 0.0e0;
  for (int _i70 = 1; _i70 <= model_levels; ++_i70)
    for (int _i69 = 1; _i69 <= rows; ++_i69)
      for (int _i68 = 1; _i68 <= row_length; ++_i68)
        n_ccn(_i68, _i69, _i70) = 0.0e0;
  for (int _i72 = 1; _i72 <= nsfix; ++_i72)
    for (int _i71 = 1; _i71 <= kbdim; ++_i71)
      zccn(_i71, _i72) = 0.0e0;
  for (int _i74 = 1; _i74 <= model_levels; ++_i74)
    for (int _i73 = 1; _i73 <= kbdim; ++_i73)
      zsmax(_i73, _i74) = 0.0e0;
  for (int _i77 = 1; _i77 <= model_levels; ++_i77)
    for (int _i76 = 1; _i76 <= rows; ++_i76)
      for (int _i75 = 1; _i75 <= row_length; ++_i75)
        smaxpc(_i75, _i76, _i77) = 0.0e0;
  for (int _i79 = 1; _i79 <= model_levels; ++_i79)
    for (int _i78 = 1; _i78 <= kbdim; ++_i78)
      zwchar(_i78, _i79) = 0.0e0;
  for (int _i82 = 1; _i82 <= model_levels; ++_i82)
    for (int _i81 = 1; _i81 <= rows; ++_i81)
      for (int _i80 = 1; _i80 <= row_length; ++_i80)
        wchar(_i80, _i81, _i82) = 0.0e0;
  for (int _i85 = 1; _i85 <= model_levels; ++_i85)
    for (int _i84 = 1; _i84 <= rows; ++_i84)
      for (int _i83 = 1; _i83 <= row_length; ++_i83)
        cdncwt(_i83, _i84, _i85) = 0.0e0;
  for (int _i88 = 1; _i88 <= model_levels; ++_i88)
    for (int _i87 = 1; _i87 <= rows; ++_i87)
      for (int _i86 = 1; _i86 <= row_length; ++_i86)
        cldflag(_i86, _i87, _i88) = 0;
  for (int _i91 = 1; _i91 <= model_levels; ++_i91)
    for (int _i90 = 1; _i90 <= rows; ++_i90)
      for (int _i89 = 1; _i89 <= row_length; ++_i89)
        cldbase(_i89, _i90, _i91) = 0.0e0;
  for (int _i94 = 1; _i94 <= model_levels; ++_i94)
    for (int _i93 = 1; _i93 <= rows; ++_i93)
      for (int _i92 = 1; _i92 <= row_length; ++_i92)
        cdncflag(_i92, _i93, _i94) = 0.0e0;
  for (int _i97 = 1; _i97 <= model_levels; ++_i97)
    for (int _i96 = 1; _i96 <= rows; ++_i96)
      for (int _i95 = 1; _i95 <= row_length; ++_i95)
        smaxflag(_i95, _i96, _i97) = 0.0e0;
  for (int _i100 = 1; _i100 <= model_levels; ++_i100)
    for (int _i99 = 1; _i99 <= rows; ++_i99)
      for (int _i98 = 1; _i98 <= row_length; ++_i98)
        wcharflag(_i98, _i99, _i100) = 0.0e0;
  for (int _i103 = 1; _i103 <= model_levels; ++_i103)
    for (int _i102 = 1; _i102 <= rows; ++_i102)
      for (int _i101 = 1; _i101 <= row_length; ++_i101)
        sigwflag(_i101, _i102, _i103) = 0.0e0;
  for (int _i106 = 1; _i106 <= model_levels; ++_i106)
    for (int _i105 = 1; _i105 <= rows; ++_i105)
      for (int _i104 = 1; _i104 <= row_length; ++_i104)
        tkeflag(_i104, _i105, _i106) = 0.0e0;
  if ((printstatus == prstatus_diag)) {
    throw std::runtime_error("ukca_activate: lines 525-581 not ported (not run in the BOMEX reference)");
  }
  ukca_abdulrazzak_ghan(kbdim, model_levels, glomap_variables_local, ptr(zesw), ptr(zn), ptr(zxtm1), ptr(ztm1), ptr(zapm1), ptr(zqm1), ptr(zrdry), nwbins, ptr(zwarr), ptr(zwpdf), ptr(zwbin), glomap_config.l_fix_ukca_hygroscopicities, ptr(zsmax), ptr(zwchar), ptr(zcdncactm), ptr(zcdncact));
  if ((printstatus == prstatus_diag)) {
    throw std::runtime_error("ukca_activate: lines 597-607 not ported (not run in the BOMEX reference)");
  }
  { const int _e107 = (*topmode);
  for (imode = 1; imode <= _e107; ++imode) {
    if (mode(imode)) {
      { const int _e108 = model_levels;
      for (k = 1; k <= _e108; ++k) {
        { std::vector<double> _rs112; int _n113 = 0;
          for (int _i111 = 1; _i111 <= kbdim; ++_i111)
            _rs112.push_back(zcdncactm(_i111, k, imode));
          for (int _i110 = 1; _i110 <= rows; ++_i110)
            for (int _i109 = 1; _i109 <= row_length; ++_i109)
              n_activated(_i109, _i110, k, imode) = _rs112[std::size_t(_n113++)];
        }
      } }
    }
  } }
  { const int _e114 = model_levels;
  for (k = 1; k <= _e114; ++k) {
    { std::vector<double> _rs118; int _n119 = 0;
      for (int _i117 = 1; _i117 <= kbdim; ++_i117)
        _rs118.push_back(zcdncact(_i117, k));
      for (int _i116 = 1; _i116 <= rows; ++_i116)
        for (int _i115 = 1; _i115 <= row_length; ++_i115)
          n_activ_sum(_i115, _i116, k) = _rs118[std::size_t(_n119++)];
    }
    for (int _i121 = 1; _i121 <= rows; ++_i121)
      for (int _i120 = 1; _i120 <= row_length; ++_i120)
        smaxpc(_i120, _i121, k) = (100.0 * (zsmax((((_i120 - (1)) + (_i121 - (1)) * (row_length)) - (0) + (1)), k)));
    { std::vector<double> _rs125; int _n126 = 0;
      for (int _i124 = 1; _i124 <= kbdim; ++_i124)
        _rs125.push_back(zwchar(_i124, k));
      for (int _i123 = 1; _i123 <= rows; ++_i123)
        for (int _i122 = 1; _i122 <= row_length; ++_i122)
          wchar(_i122, _i123, k) = _rs125[std::size_t(_n126++)];
    }
  } }
  if ((printstatus == prstatus_diag)) {
    throw std::runtime_error("ukca_activate: lines 630-644 not ported (not run in the BOMEX reference)");
  }
  std::vector<char> _mask127(std::size_t(((row_length) - (1) + 1) * ((rows) - (1) + 1) * ((model_levels) - (1) + 1)));
  for (int _i130 = 1; _i130 <= model_levels; ++_i130)
    for (int _i129 = 1; _i129 <= rows; ++_i129)
      for (int _i128 = 1; _i128 <= row_length; ++_i128)
        _mask127[std::size_t((_i128 - (1)) + (_i129 - (1)) * ((row_length) - (1) + 1) + (_i130 - (1)) * ((row_length) - (1) + 1) * ((rows) - (1) + 1))] = ((n_activ_sum(_i128, _i129, _i130) < 5.0e6));
  for (int _i133 = 1; _i133 <= model_levels; ++_i133)
    for (int _i132 = 1; _i132 <= rows; ++_i132)
      for (int _i131 = 1; _i131 <= row_length; ++_i131)
        if (_mask127[std::size_t((_i131 - (1)) + (_i132 - (1)) * ((row_length) - (1) + 1) + (_i133 - (1)) * ((row_length) - (1) + 1) * ((rows) - (1) + 1))]) n_activ_sum(_i131, _i132, _i133) = 5.0e6;
  { const int _e134 = rows;
  for (j = 1; j <= _e134; ++j) {
    { const int _e135 = row_length;
    for (i = 1; i <= _e135; ++i) {
      if (((liq_cloud_frac(i, j, 1) > 0.0) && (cloud_liq_water(i, j, 1) > 0.0))) {
        cdncwt(i, j, 1) = (liq_cloud_frac(i, j, 1) * n_activ_sum(i, j, 1));
        cldflag(i, j, 1) = 1;
        cldbase(i, j, 1) = 1.0;
        cdncflag(i, j, 1) = n_activ_sum(i, j, 1);
        smaxflag(i, j, 1) = smaxpc(i, j, 1);
        wcharflag(i, j, 1) = wchar(i, j, 1);
        sigwflag(i, j, 1) = sigw(i, j, 1);
        tkeflag(i, j, 1) = bl_tke(i, j, 1);
      }
    } }
  } }
  { const int _e136 = model_levels;
  for (k = 2; k <= _e136; ++k) {
    { const int _e137 = rows;
    for (j = 1; j <= _e137; ++j) {
      { const int _e138 = row_length;
      for (i = 1; i <= _e138; ++i) {
        if (((liq_cloud_frac(i, j, k) > 0.0) && (cloud_liq_water(i, j, k) > 0.0))) {
          cldflag(i, j, k) = 1;
          if ((cldflag(i, j, (k - 1)) == 1)) {
            if ((glomap_config.l_fix_ukca_activate_vert_rep || ((i_glomap_clim_activation_scheme == i_gc_activation_arg)))) {
              aird_fac = (zrho_3d(i, j, k) / zrho_3d(i, j, (k - 1)));
              cdncwt(i, j, k) = ((liq_cloud_frac(i, j, k) * cdncflag(i, j, (k - 1))) * aird_fac);
              cdncflag(i, j, k) = (cdncflag(i, j, (k - 1)) * aird_fac);
            } else {
              cdncwt(i, j, k) = (liq_cloud_frac(i, j, k) * cdncflag(i, j, (k - 1)));
              cdncflag(i, j, k) = cdncflag(i, j, (k - 1));
            }
            smaxflag(i, j, k) = smaxflag(i, j, (k - 1));
            wcharflag(i, j, k) = wcharflag(i, j, (k - 1));
            sigwflag(i, j, k) = sigwflag(i, j, (k - 1));
            cldbase(i, j, k) = 0.0;
            if ((k <= (bl_levels - 1))) tkeflag(i, j, k) = tkeflag(i, j, (k - 1));
          } else {
            cdncwt(i, j, k) = (liq_cloud_frac(i, j, k) * n_activ_sum(i, j, k));
            cdncflag(i, j, k) = n_activ_sum(i, j, k);
            smaxflag(i, j, k) = smaxpc(i, j, k);
            wcharflag(i, j, k) = wchar(i, j, k);
            sigwflag(i, j, k) = sigw(i, j, k);
            cldbase(i, j, k) = 1.0;
            if ((k <= (bl_levels - 1))) tkeflag(i, j, k) = bl_tke(i, j, k);
          }
        }
      } }
    } }
  } }
  if ((i_glomap_clim_activation_scheme == i_gc_activation_arg)) {
    return;
  }
  if (glomap_config.l_ukca_sfix) {
    throw std::runtime_error("ukca_activate: lines 731-742 not ported (not run in the BOMEX reference)");
  }
  if (l_ukca_mode_diags) {
    throw std::runtime_error("ukca_activate: lines 751-802 not ported (not run in the BOMEX reference)");
  }
  first = false;
}

// ukca_activate_calc_zn_zxtm1 (ukca_activate.f90 lines 810-956)
void ukca_activate_calc_zn_zxtm1(int row_length, int rows, int model_levels, int kbdim, int n_mode_tracers, double* mode_tracers_p, double* zaird_p, int ncp, lg* mode_p, int topmode, lg* component_p, double* zn_p, double* zxtm1_p) {
  using ukca_mode_setup::nmodes;
  using ukca_mode_tracer_maps_mod::mmr_index;
  using ukca_mode_tracer_maps_mod::nmr_index;
  using asad_mod::jpctr;
  V4<double> mode_tracers{mode_tracers_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (n_mode_tracers)};
  V2<double> zaird{zaird_p, 1, (kbdim), 1, (model_levels)};
  V1<lg> mode{mode_p, 1};
  V2<lg> component{component_p, 1, (nmodes), 1, (ncp)};
  V3<double> zn{zn_p, 1, (kbdim), 1, (model_levels), 1, (nmodes)};
  V4<double> zxtm1{zxtm1_p, 1, (kbdim), 1, (model_levels), 1, (nmodes), 1, (ncp)};
  const std::string routinename = "UKCA_ACTIVATE_CALC_ZN_ZXTM1";
  const int zhook_in = 0;
  const int zhook_out = 1;
  [[maybe_unused]] int icode = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int itra = uninit_value<int>();
  [[maybe_unused]] int ifirst = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ifirst = (jpctr + 1);
  for (int _i3 = 1; _i3 <= nmodes; ++_i3)
    for (int _i2 = 1; _i2 <= model_levels; ++_i2)
      for (int _i1 = 1; _i1 <= kbdim; ++_i1)
        zn(_i1, _i2, _i3) = 0.0;
  for (int _i7 = 1; _i7 <= ncp; ++_i7)
    for (int _i6 = 1; _i6 <= nmodes; ++_i6)
      for (int _i5 = 1; _i5 <= model_levels; ++_i5)
        for (int _i4 = 1; _i4 <= kbdim; ++_i4)
          zxtm1(_i4, _i5, _i6, _i7) = 0.0;
  { const int _e8 = topmode;
  for (imode = 1; imode <= _e8; ++imode) {
    if (mode(imode)) {
      itra = ((nmr_index(imode) - ifirst) + 1);
      { const int _e9 = model_levels;
      for (k = 1; k <= _e9; ++k) {
        for (int _i10 = 1; _i10 <= kbdim; ++_i10)
          zn(_i10, k, imode) = (mode_tracers(((((_i10 - (1))) % ((row_length) - (1) + 1)) - (0) + (1)), ((((_i10 - (1))) / ((row_length) - (1) + 1)) - (0) + (1)), k, itra) * zaird(_i10, k));
      } }
      { const int _e11 = ncp;
      for (icp = 1; icp <= _e11; ++icp) {
        if (component(imode, icp)) {
          itra = ((mmr_index(imode, icp) - ifirst) + 1);
          if ((itra <= 0)) {
            throw std::runtime_error("ukca_activate_calc_zn_zxtm1: lines 926-944 not ported (not run in the BOMEX reference)");
          }
          { const int _e12 = model_levels;
          for (k = 1; k <= _e12; ++k) {
            { std::vector<double> _rs16; int _n17 = 0;
              for (int _i15 = 1; _i15 <= rows; ++_i15)
                for (int _i14 = 1; _i14 <= row_length; ++_i14)
                  _rs16.push_back(mode_tracers(_i14, _i15, k, itra));
              for (int _i13 = 1; _i13 <= kbdim; ++_i13)
                zxtm1(_i13, k, imode, icp) = _rs16[std::size_t(_n17++)];
            }
          } }
        }
      } }
    }
  } }
}

// ukca_activate_calc_zrdry (ukca_activate.f90 lines 1173-1276)
void ukca_activate_calc_zrdry(int row_length, int rows, int model_levels, int kbdim, lg* mode_p, int topmode, double* zrdry_p) {
  using ukca_drydiam_field_mod::drydiam;
  using ukca_mode_setup::nmodes;
  using ukca_missing_data_mod::rmdi;
  V1<lg> mode{mode_p, 1};
  V3<double> zrdry{zrdry_p, 1, (kbdim), 1, (model_levels), 1, (nmodes)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_ACTIVATE_CALC_ZRDRY";
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int icode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i3 = 1; _i3 <= nmodes; ++_i3)
    for (int _i2 = 1; _i2 <= model_levels; ++_i2)
      for (int _i1 = 1; _i1 <= kbdim; ++_i1)
        zrdry(_i1, _i2, _i3) = rmdi;
  if (drydiam.allocated()) {
    { const int _e4 = topmode;
    for (imode = 1; imode <= _e4; ++imode) {
      if (mode(imode)) {
        { const int _e5 = model_levels;
        for (k = 1; k <= _e5; ++k) {
          l = 0;
          { const int _e6 = rows;
          for (j = 1; j <= _e6; ++j) {
            { const int _e7 = row_length;
            for (i = 1; i <= _e7; ++i) {
              l = (l + 1);
              zrdry(l, k, imode) = (drydiam(i, j, k, imode) * 0.5);
            } }
          } }
        } }
      }
    } }
    drydiam = decltype(drydiam)();
  } else {
    throw std::runtime_error("ukca_activate_calc_zrdry: lines 1269-1272 not ported (not run in the BOMEX reference)");
  }
}

// ukca_activate_calc_updraft_velocity (ukca_activate.f90 lines 1278-1355)
void ukca_activate_calc_updraft_velocity(int row_length, int rows, int model_levels, int bl_levels, double* bl_tke_p, double* sigw_p) {
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::ukca_config;
  using ukca_activate_mod::two_thirds;
  V3<double> bl_tke{bl_tke_p, 1, (row_length), 1, (rows), 1, ((bl_levels - 1))};
  V3<double> sigw{sigw_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_ACTIVATE_CALC_UPDRAFT_VELOCITY";
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (glomap_config.l_bug_repro_tke_index) {
    throw std::runtime_error("ukca_activate_calc_updraft_velocity: lines 1330-1340 not ported (not run in the BOMEX reference)");
  } else {
    { const int _e1 = (bl_levels - 1);
    for (k = 1; k <= _e1; ++k) {
      for (int _i3 = 1; _i3 <= rows; ++_i3)
        for (int _i2 = 1; _i2 <= row_length; ++_i2)
          sigw(_i2, _i3, k) = fmax2(glomap_config.sigwmin, frpow(((two_thirds * bl_tke(_i2, _i3, k))), 0.5));
      if (ukca_config.l_ukca_scale_ppe) {
        for (int _i5 = 1; _i5 <= rows; ++_i5)
          for (int _i4 = 1; _i4 <= row_length; ++_i4)
            sigw(_i4, _i5, k) = (sigw(_i4, _i5, k) * glomap_config.sigma_updraught_scaling);
      }
    } }
    { const int _e6 = model_levels;
    for (k = bl_levels; k <= _e6; ++k) {
      for (int _i8 = 1; _i8 <= rows; ++_i8)
        for (int _i7 = 1; _i7 <= row_length; ++_i7)
          sigw(_i7, _i8, k) = glomap_config.sigwmin;
    } }
  }
}

}  // namespace lfric::physics::uk
