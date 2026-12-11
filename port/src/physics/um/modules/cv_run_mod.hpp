// Mirror of cv_run_mod (UM): the convection-diagnosis items used by conv_diag,
// with the assignments of um_physics_init_mod for convection='um',
// cv_scheme='gregory_rowntree' (other schemes throw).
#pragma once

#include <stdexcept>
#include <string>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::cv_run_mod {

constexpr int imdi = -32768;
constexpr double rmdi = -32768.0 * 32768.0;
constexpr int i_convection_vn_6a = 6;
constexpr int i_cv_llcs = 10, i_cv_comorph = 12;

inline int i_convection_vn = imdi;
inline int cape_bottom = imdi, cape_top = imdi, cldbase_opt_dp = imdi, cldbase_opt_sh = imdi, cldbase_opt_md = imdi,
           cvdiag_inv = imdi, dil_plume_water_load = imdi, iconv_congestus = imdi, iconv_deep = imdi, icvdiag = imdi,
           limit_pert_opt = imdi, plume_water_load = imdi, tv1_sd_opt = imdi, cnv_cold_pools = 0;
inline int iwtcs_diag1 = 0, iwtcs_diag2 = 0;
inline double cvdiag_sh_wtest = rmdi, ent_fac_dp = rmdi, w_cape_limit = rmdi, fac_qsat = rmdi, qlmin = rmdi,
              phi_ccp = rmdi, prog_ent_grad = rmdi, prog_ent_int = rmdi, prog_ent_min = rmdi, prog_ent_max = rmdi;
inline bool l_jules_flux = false, l_reset_neg_delthvu = false, l_cvdiag_ctop_qmax = false, l_param_conv = false,
            l_wvar_for_conv = false, l_ccp_blv = false;

// The convection = 'um', cv_scheme = 'gregory_rowntree' part of um_physics_init (idempotent).
inline void init(const lfric::NamelistFile& nml) {
  const std::string conv = nml.get_string("section_choice", "convection", "none");
  if (conv != "um" && conv != "none") throw std::runtime_error("cv_run_mod: convection " + conv + " not ported");
  const bool conv_um = conv == "um";
  const std::string cv_scheme = conv_um ? nml.get_string("convection", "cv_scheme") : std::string("none");
  if (conv_um && cv_scheme != "gregory_rowntree" && cv_scheme != "lambert_lewis" &&
      cv_scheme != "comorph")
    throw std::runtime_error("cv_run_mod: cv_scheme " + cv_scheme + " not ported");
  cape_bottom = 5;
  cape_top = 50;
  cldbase_opt_dp = 8;
  cldbase_opt_sh = 0;
  cvdiag_inv = 0;
  cvdiag_sh_wtest = 0.02;
  dil_plume_water_load = 0;
  ent_fac_dp = 1.0;
  iconv_congestus = 0;
  iconv_deep = 0;
  icvdiag = 1;
  l_jules_flux = true;
  limit_pert_opt = 2;
  plume_water_load = 0;
  tv1_sd_opt = 2;
  w_cape_limit = 0.4;
  l_reset_neg_delthvu = true;
  l_cvdiag_ctop_qmax = nml.get_logical("convection", "l_cvdiag_ctop_qmax");
  if (!conv_um) {  // convection /= convection_um: only the version of the diagnosis is set
    i_convection_vn = i_convection_vn_6a;
    return;
  }
  l_param_conv = true;
  fac_qsat = 0.350;
  qlmin = nml.get_real("convection", "qlmin");
  if (cv_scheme == "lambert_lewis") {
    // case(cv_scheme_lambert_lewis): the llcs_* options are set in init_llcs; the conv_diag items stay
    i_convection_vn = i_cv_llcs;
    return;
  }
  if (cv_scheme == "comorph") {
    // case(cv_scheme_comorph): the conv_diag options are unset. (cldbase_opt_dp/sh, ent_fac_dp, w_cape_limit are
    // assigned rmdi; the integers truncate it. The CoMorph namelist items are for CoMorph itself, not ported here.)
    i_convection_vn = i_cv_comorph;
    cape_bottom = imdi;
    cape_top = imdi;
    cldbase_opt_dp = int(rmdi);
    cldbase_opt_sh = int(rmdi);
    ent_fac_dp = rmdi;
    iconv_congestus = imdi;
    iconv_deep = imdi;
    w_cape_limit = rmdi;
    l_reset_neg_delthvu = false;
    return;
  }
  i_convection_vn = i_convection_vn_6a;
  cldbase_opt_md = 2;
  cnv_cold_pools = 0;
  prog_ent_grad = nml.get_real("convection", "prog_ent_grad");
  prog_ent_int = nml.get_real("convection", "prog_ent_int");
  prog_ent_min = nml.get_real("convection", "prog_ent_min");
  prog_ent_max = nml.get_real("convection", "prog_ent_max");
}


// (added for conv_gr)
inline int adapt = imdi, termconv = imdi;
inline bool l_cloud_deep = false;
inline bool l_mom = false;
inline bool l_eman_dd = false;
inline bool l_anvil = false;
inline int anv_opt = imdi;
inline double anvil_factor = rmdi, tower_factor = rmdi;
inline bool l_snow_rain = false;
inline bool l_ccrad = false;
inline bool l_conv_hist = false;
inline bool l_conv_prog_flx = false;
inline bool l_conv_prog_precip = false;
inline bool l_prog_pert = false;
inline bool l_fcape = false;
inline bool l_ccp_parcel_md = false;
inline bool l_cv_conserve_check = false;
inline bool l_cmt_heating = false;
inline int iconv_shallow = imdi;
inline int iconv_mid = imdi;
inline int mid_cmt_opt = imdi;
inline int midtrig_opt = imdi;
inline int fdet_opt = imdi;
inline int ent_opt_dp = imdi;
inline int ent_opt_md = imdi;
inline int mdet_opt_md = imdi;
inline int sh_pert_opt = imdi;
inline int md_pert_opt = imdi;
inline int dd_opt = imdi;
inline int cnv_wat_load_opt = imdi;
inline int cca2d_sh_opt = imdi;
inline int cca2d_md_opt = imdi;
inline int ccw_for_precip_opt = imdi;
inline int pr_melt_frz_opt = imdi;
inline double cca_sh_knob = rmdi;
inline double cca_md_knob = rmdi;
inline double ccw_sh_knob = rmdi;
inline double ccw_md_knob = rmdi;
inline double r_det = rmdi;
inline double cape_ts_min = rmdi;
inline double cape_ts_max = rmdi;
inline double c_mass_sh = rmdi;
inline double mparwtr = rmdi;
inline double mid_cnv_pmin = rmdi;
inline double orig_mdet_fac = rmdi;
inline double tice = rmdi;
inline double t_melt_snow = rmdi;
inline double ent_fac_sh = rmdi;
inline double ent_fac_md = rmdi;
inline double cape_timescale = rmdi;
inline double cpress_term = rmdi;
inline double eff_dcfl = rmdi;
inline double eff_dcff = rmdi;
inline double efrac = rmdi;
inline double thpixs_mid = rmdi;


// (added for conv_gr)
inline bool l_safe_conv = false;
inline bool l_conv_prog_dtheta = false;
inline bool l_conv_prog_dq = false;
inline int n_conv_calls = imdi;
inline double tau_conv_prog_precip = rmdi;
inline double tau_conv_prog_dtheta = rmdi;
inline double tau_conv_prog_dq = rmdi;
constexpr double qmin_conv = 1.0e-8;

// Lambert-Lewis (llcs) options (cv_run_mod.f90 declarations).
constexpr int llcs_opt_all_rain = 0, llcs_opt_all_cloud = 1, llcs_opt_crit_condens = 2, llcs_opt_const_frac = 3;
inline int llcs_cloud_precip = imdi;
inline double llcs_rhcrit = rmdi, llcs_timescale = rmdi, llcs_detrain_coef = rmdi, llcs_rain_frac = rmdi;

// The cv_scheme = lambert_lewis case of um_physics_init_mod, plus the llcs_first_outer
// block. Sets the llcs_* options the llcs scheme reads. Idempotent.
inline void init_llcs(const lfric::NamelistFile& nml) {
  init(nml);
  const bool lambert = nml.get_string("section_choice", "convection", "none") == "um" &&
                       nml.get_string("convection", "cv_scheme", "none") == "lambert_lewis";
  const bool first_outer = nml.get_logical("convection", "llcs_first_outer", false);
  if (lambert || first_outer) {
    if (nml.get_string("section_choice", "cloud", "none") == "pc2") {
      llcs_cloud_precip = llcs_opt_crit_condens;
      llcs_detrain_coef = 0.6;
    } else {
      llcs_cloud_precip = llcs_opt_all_rain;
    }
    llcs_rhcrit = 0.8;
    llcs_timescale = 3600.0;
  }
}

// The cv_scheme = gregory_rowntree case of um_physics_init_mod (convection = um), for the
// items conv_gr uses; the first part (conv_diag items) is init() above.  Idempotent.
inline void init_gr(const lfric::NamelistFile& nml) {
  init(nml);
  mparwtr = nml.get_real("convection", "mparwtr");
  adapt = 8;
  anv_opt = 0;  // anv_pressure
  anvil_factor = 1.0;
  tower_factor = 1.0;
  cape_ts_max = 14400.0;
  cape_ts_min = 1800.0;
  cape_timescale = nml.get_real("convection", "cape_timescale");
  cca2d_md_opt = 2;
  cca2d_sh_opt = 2;
  cca_md_knob = nml.get_real("convection", "cca_md_scaling");
  cca_sh_knob = 0.40;
  ccw_for_precip_opt = 4;
  ccw_md_knob = 1.00;
  ccw_sh_knob = 1.00;
  cnv_wat_load_opt = 0;
  cpress_term = nml.get_real("convection", "cpress_term");
  dd_opt = 1;
  eff_dcff = 3.0;
  eff_dcfl = 1.0;
  efrac = nml.get_real("convection", "efrac");
  ent_fac_md = 1.00;
  ent_opt_dp = 7;
  ent_opt_md = 6;
  fdet_opt = 2;
  iconv_mid = 1;
  iconv_shallow = 1;
  l_cloud_deep = true;
  l_anvil = true;
  l_ccrad = true;
  l_cmt_heating = true;
  l_conv_prog_precip = true;
  l_conv_prog_dtheta = nml.get_logical("convection", "l_conv_prog_dtheta");
  l_conv_prog_dq = nml.get_logical("convection", "l_conv_prog_dq");
  l_cv_conserve_check = true;
  l_fcape = true;
  l_mom = true;
  l_prog_pert = false;
  l_safe_conv = true;
  md_pert_opt = 1;  // md_pert_efrac
  mdet_opt_md = 0;
  mid_cmt_opt = 2;
  mid_cnv_pmin = 10000.00;
  midtrig_opt = 2;  // mtrig_ntml
  n_conv_calls = nml.get_int("convection", "number_of_convection_substeps");
  pr_melt_frz_opt = 2;
  r_det = nml.get_real("convection", "r_det");
  sh_pert_opt = 1;
  t_melt_snow = 276.15;
  termconv = 2;
  tice = 263.1500;
  thpixs_mid = nml.get_real("convection", "thpixs_mid");
  tau_conv_prog_precip = 10800.0;
  tau_conv_prog_dtheta = 2700.0;
  tau_conv_prog_dq = 2700.0;
  ent_fac_sh = nml.get_real("convection", "ent_fac_sh");
  c_mass_sh = nml.get_real("convection", "c_mass_sh");
  orig_mdet_fac = nml.get_real("convection", "orig_mdet_fac");
  // l_eman_dd, l_snow_rain, l_conv_hist, l_conv_prog_flx, l_ccp_parcel_md keep their module defaults (.false.)
}


// (added for conv_gr)
constexpr int i_convection_vn_5a = 5;

}  // namespace lfric::physics::cv_run_mod
