// glomap_clim_pop_md_mdt_nd_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/glomap_clim_pop_md_mdt_nd_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"

namespace lfric::physics::uk {

// ukca_calc_md_mdt_nd (glomap_clim_pop_md_mdt_nd_mod.f90 lines 52-325)
void ukca_calc_md_mdt_nd(int i_mode_setup_local, int n_points, glomap_variables_type& glomap_variables_local, double* aird_p, double* mmr1d_p, double* nmr1d_p, double* md_p, double* mdt_p, double* nd_p) {
  using ukca_constants::m_air;
  using ukca_config_specification_mod::i_sussbcoc_5mode;
  using ukca_config_specification_mod::i_sussbcocdu_7mode;
  using ukca_mode_setup::component_list_by_cp_sussbcoc_5mode;
  using ukca_mode_setup::component_list_by_cp_sussbcocdu_7mode;
  using ukca_mode_setup::component_list_by_mode_sussbcoc_5mode;
  using ukca_mode_setup::component_list_by_mode_sussbcocdu_7mode;
  using ukca_mode_setup::mode_list_sussbcoc_5mode;
  using ukca_mode_setup::mode_list_sussbcocdu_7mode;
  using ukca_mode_setup::ncp_list_sussbcoc_5mode;
  using ukca_mode_setup::ncp_list_sussbcocdu_7mode;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::nmodes_list_sussbcoc_5mode;
  using ukca_mode_setup::nmodes_list_sussbcocdu_7mode;
  V1<double> aird{aird_p, 1};
  V3<double> mmr1d{mmr1d_p, 1, (n_points), 1, (nmodes), 1, (glomap_variables_local.ncp)};
  V2<double> nmr1d{nmr1d_p, 1, (n_points), 1, (nmodes)};
  V3<double> md{md_p, 1, (n_points), 1, (nmodes), 1, (glomap_variables_local.ncp)};
  V2<double> mdt{mdt_p, 1, (n_points), 1, (nmodes)};
  V2<double> nd{nd_p, 1, (n_points), 1, (nmodes)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_CALC_MD_MDT_ND";
  [[maybe_unused]] A2<lg> mask(1, n_points, 1, nmodes);
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int loop = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] int nmodes_list_local = uninit_value<int>();
  [[maybe_unused]] int ncp_list_local = uninit_value<int>();
  [[maybe_unused]] A1<int> mode_list_local;
  [[maybe_unused]] A1<int> component_list_by_mode_local;
  [[maybe_unused]] A1<int> component_list_by_cp_local;
  [[maybe_unused]] A1<double> m_air_div_mm(1, glomap_variables_local.ncp);
  [[maybe_unused]] A2<double> mmid_times_mfrac_0(1, nmodes, 1, glomap_variables_local.ncp);
  [[maybe_unused]] int ierrcode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] A1<double> mdtmin(1, nmodes);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ([&]() { for (int _i1 = 1; _i1 <= n_points; ++_i1) for (int _i2 = 1; _i2 <= nmodes; ++_i2) if ((nmr1d(_i1, _i2) < 0.0)) return true; return false; }()) {
    throw std::runtime_error("ukca_calc_md_mdt_nd: lines 156-160 not ported (not run in the BOMEX reference)");
  }
  if ([&]() { for (int _i3 = 1; _i3 <= n_points; ++_i3) for (int _i4 = 1; _i4 <= nmodes; ++_i4) for (int _i5 = 1; _i5 <= glomap_variables_local.ncp; ++_i5) if ((mmr1d(_i3, _i4, _i5) < 0.0)) return true; return false; }()) {
    throw std::runtime_error("ukca_calc_md_mdt_nd: lines 164-168 not ported (not run in the BOMEX reference)");
  }
  { const auto _c6 = i_mode_setup_local;
  if (_c6 == i_sussbcoc_5mode) {
    nmodes_list_local = nmodes_list_sussbcoc_5mode;
    ncp_list_local = ncp_list_sussbcoc_5mode;
  }
  else if (_c6 == i_sussbcocdu_7mode) {
    nmodes_list_local = nmodes_list_sussbcocdu_7mode;
    ncp_list_local = ncp_list_sussbcocdu_7mode;
  }
  else {
    ierrcode = 1;
    throw std::runtime_error("ukca_calc_md_mdt_nd: error exit (ereport)");
  }
  }
  mode_list_local = A1<int>(1, nmodes_list_local);
  component_list_by_mode_local = A1<int>(1, ncp_list_local);
  component_list_by_cp_local = A1<int>(1, ncp_list_local);
  { const auto _c7 = i_mode_setup_local;
  if (_c7 == i_sussbcoc_5mode) {
    for (int _i8 = mode_list_local.lb(1); _i8 <= mode_list_local.ub(1); ++_i8)
      mode_list_local(_i8) = mode_list_sussbcoc_5mode((_i8 - (mode_list_local.lb(1)) + (1)));
    for (int _i9 = component_list_by_mode_local.lb(1); _i9 <= component_list_by_mode_local.ub(1); ++_i9)
      component_list_by_mode_local(_i9) = component_list_by_mode_sussbcoc_5mode((_i9 - (component_list_by_mode_local.lb(1)) + (1)));
    for (int _i10 = component_list_by_cp_local.lb(1); _i10 <= component_list_by_cp_local.ub(1); ++_i10)
      component_list_by_cp_local(_i10) = component_list_by_cp_sussbcoc_5mode((_i10 - (component_list_by_cp_local.lb(1)) + (1)));
  }
  else if (_c7 == i_sussbcocdu_7mode) {
    for (int _i11 = mode_list_local.lb(1); _i11 <= mode_list_local.ub(1); ++_i11)
      mode_list_local(_i11) = mode_list_sussbcocdu_7mode((_i11 - (mode_list_local.lb(1)) + (1)));
    for (int _i12 = component_list_by_mode_local.lb(1); _i12 <= component_list_by_mode_local.ub(1); ++_i12)
      component_list_by_mode_local(_i12) = component_list_by_mode_sussbcocdu_7mode((_i12 - (component_list_by_mode_local.lb(1)) + (1)));
    for (int _i13 = component_list_by_cp_local.lb(1); _i13 <= component_list_by_cp_local.ub(1); ++_i13)
      component_list_by_cp_local(_i13) = component_list_by_cp_sussbcocdu_7mode((_i13 - (component_list_by_cp_local.lb(1)) + (1)));
  }
  }
  { const int _e14 = ncp_list_local;
  for (m = 1; m <= _e14; ++m) {
    imode = component_list_by_mode_local(m);
    icp = component_list_by_cp_local(m);
    m_air_div_mm(icp) = (m_air / glomap_variables_local.mm(icp));
    mmid_times_mfrac_0(imode, icp) = (glomap_variables_local.mmid(imode) * glomap_variables_local.mfrac_0(imode, icp));
  } }
  { const int _e15 = nmodes_list_local;
  for (m = 1; m <= _e15; ++m) {
    imode = mode_list_local(m);
    mdtmin(imode) = (glomap_variables_local.mlo(imode) * 0.001);
  } }
  { const int _e16 = nmodes;
  for (imode = 1; imode <= _e16; ++imode) {
    { const int _e17 = n_points;
    for (loop = 1; loop <= _e17; ++loop) {
      mdt(loop, imode) = 0.0;
      nd(loop, imode) = 0.0;
      mask(loop, imode) = false;
    } }
  } }
  { const int _e18 = glomap_variables_local.ncp;
  for (icp = 1; icp <= _e18; ++icp) {
    { const int _e19 = nmodes;
    for (imode = 1; imode <= _e19; ++imode) {
      { const int _e20 = n_points;
      for (loop = 1; loop <= _e20; ++loop) {
        md(loop, imode, icp) = 0.0;
      } }
    } }
  } }
  { const int _e21 = nmodes_list_local;
  for (m = 1; m <= _e21; ++m) {
    imode = mode_list_local(m);
    { const int _e22 = n_points;
    for (loop = 1; loop <= _e22; ++loop) {
      nd(loop, imode) = (nmr1d(loop, imode) * aird(loop));
      mask(loop, imode) = ((nd(loop, imode) > glomap_variables_local.num_eps(imode)));
    } }
  } }
  { const int _e23 = ncp_list_local;
  for (m = 1; m <= _e23; ++m) {
    icp = component_list_by_cp_local(m);
    imode = component_list_by_mode_local(m);
    { const int _e24 = n_points;
    for (loop = 1; loop <= _e24; ++loop) {
      if (mask(loop, imode)) {
        md(loop, imode, icp) = (((mmr1d(loop, imode, icp) * m_air_div_mm(icp)) * aird(loop)) / nd(loop, imode));
      } else {
        md(loop, imode, icp) = mmid_times_mfrac_0(imode, icp);
      }
      mdt(loop, imode) = (mdt(loop, imode) + md(loop, imode, icp));
    } }
  } }
  { const int _e25 = nmodes_list_local;
  for (m = 1; m <= _e25; ++m) {
    imode = mode_list_local(m);
    { const int _e26 = n_points;
    for (loop = 1; loop <= _e26; ++loop) {
      mask(loop, imode) = ((mdt(loop, imode) < mdtmin(imode)));
      if (mask(loop, imode)) {
        nd(loop, imode) = 0.0;
        mdt(loop, imode) = glomap_variables_local.mmid(imode);
      }
    } }
  } }
  component_list_by_cp_local = decltype(component_list_by_cp_local)();
  component_list_by_mode_local = decltype(component_list_by_mode_local)();
  mode_list_local = decltype(mode_list_local)();
  return;
}

}  // namespace lfric::physics::uk
