// ls_ppn (UM large_scale_precipitation/ls_ppn.f90): the large-scale precipitation scheme driver.
#pragma once

namespace lfric::physics {

// ls_ppn_mod: ls_ppn, for the LFRic call from mphys_kernel_mod (the arguments that matter; the others are
// unused or unported). ni = tdims%i_len = lspice_dim1 = land_points, nz = model levels; arrays are the
// Fortran's (ni,1,nz) arrays, flat, with r_theta_levels (ni,1,0:nz).
struct LsPpnArgs {
  int ni = 0, nz = 0;
  double* p_theta_levels = nullptr;
  double* deltaz = nullptr;
  double *r_theta_levels = nullptr, *r_rho_levels = nullptr;
  double *cf = nullptr, *cfl = nullptr, *cff = nullptr;
  double* precfrac = nullptr;  // prognostic precipitation fraction (l_mcr_precfrac)
  const double* rhcrit = nullptr;  // rhcrit(1,1,k) = rhcrit[k-1]
  const double* f_arr = nullptr;   // f_arr(3,ni,1,nz)
  const double* cos_theta_latitude = nullptr;
  double *rho_r2 = nullptr, *rho_dry = nullptr;
  double *q = nullptr, *qcf = nullptr, *qcl = nullptr, *qcf2 = nullptr, *qrain = nullptr, *qgraup = nullptr, *t = nullptr;
  double *u_on_p = nullptr, *v_on_p = nullptr;
  const double* ukca_cdnc = nullptr;
  double *lsrain = nullptr, *lssnow = nullptr, *lsgraup_mean = nullptr;
  double *lsrain3d = nullptr, *lssnow3d = nullptr, *lsgraup3d = nullptr, *rainfrac3d = nullptr;
  double *n_drop_tpr = nullptr, *n_drop_3d = nullptr;
  double *rhodz_dry = nullptr, *rhodz_moist = nullptr;
  double* ls_rainfrac = nullptr;
  const int* land_index = nullptr;
  int land_points = 0;
  bool l_var_rainfrac = false;
  const double *hmteff = nullptr, *zb = nullptr;
  double* tnuc_new = nullptr;
  double* aerosol = nullptr;  // the murk (l_murk_advect): scavenged by the precipitation of each level
  // (ni,1,nz) process rates for mphys_diags_mod (nullptr when the switch is off)
  double *praut = nullptr, *pracw = nullptr, *piacw = nullptr, *psacw = nullptr;
  double* dbz_tot = nullptr;  // (ni,1,nz) the total radar reflectivity (l_ref_diag)
};

void ls_ppn(LsPpnArgs& a);

}  // namespace lfric::physics
