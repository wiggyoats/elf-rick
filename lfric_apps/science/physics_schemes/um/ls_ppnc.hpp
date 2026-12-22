// ls_ppnc (UM large_scale_precipitation/ls_ppnc.f90): gathers the points of one level that need the
// microphysics, runs lsp_ice on them in real_lsprec (single) precision and scatters the results.
#pragma once

namespace lfric::physics {

// The dummy arguments of ls_ppnc (real_umphys = double). The per-level fields point at element
// (1,1,level) of the caller's (ni,1,nz) arrays; r_theta_levels is the whole (ni,1,0:nz) array.
struct LsPpncArgs {
  int level = 0;
  const int* ix = nullptr;  // ix(n,1): the i index of each of the n points (1-based)
  int n = 0;
  int ni = 0;  // tdims%i_len
  double *lsrain = nullptr, *lssnow = nullptr, *lssnow2 = nullptr, *lsgraup = nullptr, *droplet_flux = nullptr;
  double *cf = nullptr, *cfl = nullptr, *cff = nullptr, *qcf = nullptr, *qcl = nullptr, *t = nullptr;
  double *qcf2 = nullptr, *qrain = nullptr, *qgraup = nullptr, *n_drop_out = nullptr, *aerosol = nullptr, *q = nullptr;
  const double *tnuc_new = nullptr, *n_drop_tpr = nullptr, *hmteff = nullptr, *zb = nullptr;
  const double *p_theta_levels = nullptr, *r_theta_levels = nullptr, *deltaz = nullptr, *rhodz_dry = nullptr;
  const double *rhodz_moist = nullptr, *rhcrit = nullptr, *f_arr = nullptr, *cos_theta_latitude = nullptr;
  double *vfall = nullptr, *vfall2 = nullptr, *vfall_rain = nullptr, *vfall_graup = nullptr;
  double *frac_ice_above = nullptr, *cttemp = nullptr, *rainfrac = nullptr;
  const double* rainfrac_impr = nullptr;
  double *precfrac_k = nullptr, *precfrac_fall = nullptr;  // precfrac_k: level k of the prognostic fraction
  int niters_mp = 0;
  const double *uk = nullptr, *vk = nullptr, *ukp1 = nullptr, *vkp1 = nullptr;
  // process rates (mphys_diags_mod) at this level: written when the l_*_diag switch is on
  double *praut = nullptr, *pracw = nullptr, *piacw = nullptr, *psacw = nullptr;
  double* dbz_tot = nullptr;  // the total radar reflectivity (l_ref_diag)
};

// ls_ppnc_mod: ls_ppnc
void ls_ppnc(LsPpncArgs& a);

}  // namespace lfric::physics
