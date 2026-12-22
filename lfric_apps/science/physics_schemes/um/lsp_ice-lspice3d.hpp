// lsp_ice (UM large_scale_precipitation/lsp_ice-lspice3d.f90): the mixed-phase precipitation scheme
// on a set of points (real_lsprec = float).
#pragma once

namespace lfric::physics {

// The dummy arguments of lsp_ice, under the Fortran's names (of the radar reflectivity's dbz_* only the total; l_ref_diag is
// dbz_tot not being null).
struct LspIceArgs {
  int points = 0;
  int niters_mp = 0;
  const float *p = nullptr, *deltaz = nullptr, *rhodz_dry = nullptr, *rhodz_moist = nullptr, *rhcpt = nullptr;
  const float *hmteff = nullptr, *zb = nullptr, *tnuc_new = nullptr, *n_drop_tpr = nullptr;
  const float *rainfrac_impr = nullptr, *uk = nullptr, *vk = nullptr, *ukp1 = nullptr, *vkp1 = nullptr;
  const float *r_theta_levels_c = nullptr, *fv_cos_theta_latitude_c = nullptr, *r_theta_surf_c = nullptr;
  const float *f_arr1 = nullptr, *f_arr2 = nullptr, *f_arr3 = nullptr;
  const bool* bland = nullptr;
  float *qcf = nullptr, *qcl = nullptr, *q = nullptr, *qcf2 = nullptr, *qrain = nullptr, *qgraup = nullptr;
  float *n_drop_out = nullptr, *rainrate = nullptr, *vf_rain = nullptr, *snow_agg = nullptr, *vf_agg = nullptr;
  float *snow_cry = nullptr, *vf_cry = nullptr, *grauprate = nullptr, *vf_graup = nullptr;
  float *droplet_flux = nullptr, *frac_ice_above = nullptr, *frac_agg = nullptr, *cttemp = nullptr;
  float *rainfrac = nullptr, *precfrac_k = nullptr, *precfrac_fall = nullptr, *t = nullptr;
  float *cfkeep = nullptr, *cfliqkeep = nullptr, *cficekeep = nullptr;
  float *psdep = nullptr, *psaut = nullptr, *psacw = nullptr, *psacr = nullptr, *psaci = nullptr, *psmlt = nullptr;
  float *psmltevp = nullptr, *praut = nullptr, *pracw = nullptr, *prevp = nullptr, *pgaut = nullptr;
  float *pgacw = nullptr, *pgacs = nullptr, *pgmlt = nullptr, *pifrw = nullptr, *pifrr = nullptr, *piprm = nullptr;
  float *piprr = nullptr, *pidep = nullptr, *piacw = nullptr, *piacr = nullptr, *pimlt = nullptr;
  float *pimltevp = nullptr, *pifall = nullptr, *psfall = nullptr, *prfall = nullptr, *pgfall = nullptr;
  float *plset = nullptr, *plevpset = nullptr, *sfwater = nullptr, *sfrain = nullptr, *sfsnow = nullptr;
  float* dbz_tot = nullptr;
  float *vm_cry = nullptr, *vm_agg = nullptr, *vtbranch_flag = nullptr, *vm_used = nullptr;
};

// lsp_ice_mod: lsp_ice
void lsp_ice(LspIceArgs& a);

}  // namespace lfric::physics
