// cosp_mod (socrates/cosp_control/cosp_mod.f90): the interface to COSP2 that the LFRic cosp kernel calls.
// Phase 2 of the COSP port: the ISCCP simulator (icarus) and the ctp-tau histogram. COSP itself works in
// single precision (cosp_kinds: wp = sp); the arguments and the diagnostics are double (RealExt).
// The CALIPSO simulator (lidar_optics, lidar_subcolumn/column, cosp_stats vertical regrid) is phase 3: cosp()
// throws when a CALIPSO diagnostic is requested, unless LFRIC_COSP_PHASE2_ONLY is set, in which case the CALIPSO
// diagnostics are left unfilled.
#pragma once

#include "physics/socrates/frt.hpp"

namespace lfric::physics::cosp_mod {

// cospdiag (cosp_def_diag): pointers into the kernel's diagnostics, nullptr when not requested. Each is the
// start of the field's data for the profile 1 of the kernel call, profile index fastest after the leading
// dimensions listed here (Fortran order).
struct CospDiag {
  double* calipso_low_level_cl = nullptr;       // (n_profile)
  double* calipso_low_level_cl_mask = nullptr;
  double* calipso_mid_level_cl = nullptr;
  double* calipso_mid_level_cl_mask = nullptr;
  double* calipso_high_level_cl = nullptr;
  double* calipso_high_level_cl_mask = nullptr;
  double* ctp_tau_histogram = nullptr;          // (7 tau bins, 7 pressure bins, n_profile)
  double* calipso_cf_40_liq = nullptr;          // (40, n_profile)
  double* calipso_cf_40_ice = nullptr;
  double* calipso_cf_40_undet = nullptr;
  double* calipso_cf_40_mask = nullptr;
  double* calipso_cfad_sr_40 = nullptr;         // (15 SR bins, 40, n_profile)
  double* calipso_tot_backscatter = nullptr;    // (0:nlayers, n_subcol_gen, n_profile)
  int n_subcol_gen = 0;
};

// cosp: the profiles of one cloud-layer group (profile_list, npoints of them) with nclds cloud layers and ncolumns
// subcolumns. The (level, profile) arrays are as the kernel's (l_profile_last = true: the only use in LFRic).
void cosp(int nlevels, int npoints, int ncolumns, int nclds, const Fa<int, 1>& ncldy, const Fa<double, 2>& p_full_levels,
          const Fa<double, 2>& p_half_levels, const Fa<double, 2>& hgt_full_levels, const Fa<double, 2>& hgt_half_levels,
          const Fa<double, 2>& d_mass, const Fa<double, 2>& t_n, const Fa<double, 2>& q_n, const Fa<double, 2>& w_cloud,
          const Fa<double, 2>& condensed_mix_ratio_water, const Fa<double, 2>& condensed_mix_ratio_ice,
          const Fa<double, 2>& cosp_crain, const Fa<double, 2>& cosp_csnow, const Fa<double, 2>& condensed_re_water,
          const Fa<double, 2>& condensed_re_ice, const Fa<double, 2>& cloud_extinction,
          const Fa<double, 2>& cloud_absorptivity, const Fa<double, 2>& frac_cloud_water,
          const Fa<double, 2>& frac_cloud_ice, const Fa<double, 3>& clw_sub_full, const Fa<double, 1>& t_surf,
          const Fa<double, 1>& p_surf, const Fa<double, 1>& hgt_surf, const Fa<double, 1>& cosp_sunlit, double x1r,
          double x1g, double x2r, double x2g, double x4g, CospDiag& cosp_diag, const Fa<int, 1>& profile_list);

}  // namespace lfric::physics::cosp_mod
