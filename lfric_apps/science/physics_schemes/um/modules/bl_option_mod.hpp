// Mirror of bl_option_mod (UM): the items the explicit boundary layer uses,
// with the assignments of um_physics_init_mod for boundary_layer='um',
// bl_scheme='Kprof' (the other schemes throw).
#pragma once

#include <stdexcept>
#include <string>

#include "infrastructure/namelist.hpp"
#include "science/physics_schemes/um/modules/turb_diff_mod.hpp"

namespace lfric::physics::bl_option_mod {

constexpr double rmdi = -32768.0 * 32768.0;
constexpr int imdi = -32768;

constexpr int off = 0, on = 1;
// sbl_op
constexpr int long_tails = 0, sharpest = 1, sharp_sea_long_land = 2, mes_tails = 3, louis_tails = 4, sharp_sea_mes_land = 6,
              lem_stability = 7, sharp_sea_louis_land = 8, equilibrium_sbl = 9;
// i_interp_local
constexpr int i_interp_local_gradients = 1, i_interp_local_cf_dbdz = 2;
// cbl_op
constexpr int um_std = 0, neut_cbl = 1, lem_conven = 2, lem_std = 3, lem_adjust = 4;
// local_fa
constexpr int to_sharp_across_1km = 1, ntml_level_corrn = 2, free_trop_layers = 3, smooth_to_bdys = 4;
constexpr int except_disc_inv = 2;
// sg_orog_mixing
constexpr int extended_tail = 1, sg_shear = 2, sg_shear_enh_lambda = 3;
// flux_bc_opt
constexpr int interactive_fluxes = 0, specified_fluxes_only = 1, specified_fluxes_tstar = 2, specified_fluxes_cd = 3;
// idyndiag
constexpr int DynDiag_ZL = 1, DynDiag_ZL_corrn = 2, DynDiag_ZL_CuOnly = 3, DynDiag_Ribased = 4;
// flux_grad
constexpr int Locketal2000 = 0, HoltBov1993 = 1, LockWhelan2006 = 2;
constexpr int entr_taper_zh = 2;
// sc_diag_opt
constexpr int sc_diag_orig = 0, sc_diag_cu_relax = 1, sc_diag_cu_rh_max = 2, sc_diag_all_rh_max = 3;
// kprof_cu
constexpr int klcl_entr = 1, buoy_integ = 2, buoy_integ_low = 3;
// bl_res_inv
constexpr int cosine_inv_flux = 1, target_inv_profile = 2;
// blending_option
constexpr int blend_allpoints = 1, blend_except_cu = 2, blend_gridindep_fa = 3, blend_cth_shcu_only = 4;
// ng_stress
constexpr int BrownGrant97 = 1, BrownGrant97_limited = 2, BrownGrant97_original = 3;
// dzrad_disc_opt
constexpr int dzrad_ntm1 = 1, dzrad_1p5dz = 2;
constexpr int LockMailhot2004 = 1, Prandtl = LockMailhot2004;
constexpr int trweights1 = on, Buoyrev_feedback = 1, entr_enhance_by_cu = Buoyrev_feedback, Variable_RiC = on;
constexpr int i_bl_vn_9c = 3, i_bl_vn_1a = 1;

constexpr double WeightLouisToLong = 0.0, lambda_max_nml = 500.0, lambda_fac = 0.15, max_stress_grad = 0.05,
                 max_cu_depth = 250.0, t_drain = 1800.0, h_scale = 1500.0, pr_max = 5.0, beta_bl = 0.15, beta_fa = 1.0,
                 linear1 = 0.25, linear0 = 4.0, rlinfac = 1.0 / (linear0 - linear1), RiCrit_sharp = 0.25,
                 a_grad_adj = 3.26, max_t_grad = 1.0e-3, Muw_SBL = 1.5, Mwt_SBL = 1.0, one_third = 1.0 / 3.0,
                 two_thirds = 2.0 * one_third, zero = 0.0, one = 1.0, one_half = 1.0 / 2.0, max_tke = 5.0,
                 sc_cftol = 0.1;
constexpr bool L_SBLco = true;
constexpr double rbl_eps = 2.220446049250313e-16;  // um_types: epsilon(0.0_r_bl)

inline int i_bl_vn = imdi, sbl_op = imdi, i_interp_local = imdi, cbl_op = imdi, local_fa = imdi, Keep_Ri_FA = imdi,
           sg_orog_mixing = imdi, fric_heating = imdi, flux_bc_opt = imdi, idyndiag = imdi, flux_grad = imdi,
           entr_smooth_dec = imdi, sc_diag_opt = imdi, kprof_cu = imdi, bl_res_inv = imdi, blending_option = imdi,
           ng_stress = imdi, dzrad_disc_opt = imdi, num_sweeps_bflux = imdi, nl_bl_levels = imdi;
inline int ishear_bl = on, non_local_bl = on;
inline double ritrans = rmdi, cbl_mix_fac_nml = rmdi, lambda_min_nml = rmdi, c_gust = rmdi, z_nl_bl_levels = rmdi,
              zhloc_depth_fac = rmdi, near_neut_z_on_l = rmdi, dec_thres_cloud = rmdi, dec_thres_cu = rmdi,
              shallow_cu_maxtop = rmdi, a_ent_shr_nml = rmdi, a_ent_2 = rmdi, tke_diag_fac = rmdi, puns = rmdi,
              pstb = rmdi;
inline bool l_use_surf_in_ri = false, l_use_sml_dsc_fixes = false, l_reset_dec_thres = false, l_new_kcloudtop = false,
            l_conv_tke = false, improved_tke_diag = false, l_noice_in_turb = false, l_converge_ga = false,
            cap_blended_ml = false;
// alpha_cd(1) = 2.0, alpha_cd(2:bl_levels) = 1.5
inline double alpha_cd(int k) { return k == 1 ? 2.0 : 1.5; }
// &blayer bl_mix_w (w mixed by tr_mix in bl_exp) and &mixing fullstress (its diagonal terms doubled)
inline bool bl_mix_w = false, fullstress = false;

// The boundary_layer='um', bl_scheme='Kprof' part of um_physics_init (idempotent).
// nl_bl_levels comes from um_domain_init (set by the caller from the grid).
inline void init(const lfric::NamelistFile& nml) {
  bl_mix_w = nml.get_logical("blayer", "bl_mix_w", false);
  fullstress = nml.get_logical("mixing", "fullstress", false);
  const std::string bl_scheme = nml.get_string("blayer", "bl_scheme");
  if (bl_scheme != "Kprof" && bl_scheme != "HoC") throw std::runtime_error("bl_option_mod: bl_scheme " + bl_scheme + " not ported");
  const bool hoc = bl_scheme == "HoC";
  turb_diff_mod::init(nml);  // smagorinsky 2d_smag: blending_option off, sub-filter horizontal only
  const std::string cbl = nml.get_string("blayer", "cbl_opt");
  if (cbl == "conventional") cbl_op = lem_conven;
  else if (cbl == "standard") cbl_op = lem_std;
  else if (cbl == "adjustable") cbl_op = lem_adjust;
  const std::string fbc = nml.get_string("blayer", "flux_bc_opt");
  if (fbc == "interactive" || fbc == "specified_tstar") flux_bc_opt = interactive_fluxes;
  else if (fbc == "specified_scalars") flux_bc_opt = specified_fluxes_only;
  else if (fbc == "specified_scalars_tstar") flux_bc_opt = specified_fluxes_tstar;
  flux_grad = off;
  fric_heating = nml.get_logical("blayer", "fric_heating") ? on : off;
  l_noice_in_turb = nml.get_logical("blayer", "noice_in_turb");
  lambda_min_nml = 40.0;
  const std::string fam = nml.get_string("blayer", "free_atm_mix");
  if (fam == "to_sharp") local_fa = to_sharp_across_1km;
  else if (fam == "ntml_corrected") local_fa = ntml_level_corrn;
  else if (fam == "free_trop_layer") local_fa = free_trop_layers;
  else if (fam == "smooth_to_boundaries") local_fa = smooth_to_bdys;
  pstb = 2.0;
  puns = nml.get_real("blayer", "p_unstable");
  ritrans = 0.1;
  const std::string sbl = nml.get_string("blayer", "sbl_opt");
  if (sbl == "sharpest") sbl_op = sharpest;
  else if (sbl == "sharp_sea_mes_land") sbl_op = sharp_sea_mes_land;
  else if (sbl == "lem") sbl_op = lem_stability;
  const std::string sgo = nml.get_string("blayer", "sg_orog_mixing");
  if (sgo == "none") sg_orog_mixing = off;
  else if (sgo == "shear_plus_lambda") sg_orog_mixing = sg_shear_enh_lambda;
  if (hoc) {
    // the bl_scheme_HoC case (the Mellor-Yamada options are set by hoc::init_hoc)
    i_bl_vn = i_bl_vn_1a;
    ishear_bl = off;
    non_local_bl = on;
    blending_option = off;  // (both HoC blendings)
    return;
  }
  i_bl_vn = i_bl_vn_9c;
  a_ent_shr_nml = nml.get_real("blayer", "a_ent_shr");
  a_ent_2 = nml.get_real("blayer", "a_ent_2");
  dec_thres_cloud = nml.get_real("blayer", "dec_thres_cloud");
  dec_thres_cu = nml.get_real("blayer", "dec_thres_cu");
  const std::string esd = nml.get_string("blayer", "entr_smooth_dec");
  if (esd == "off") entr_smooth_dec = off;
  else if (esd == "on") entr_smooth_dec = on;
  else if (esd == "taper_zh") entr_smooth_dec = entr_taper_zh;
  const std::string dzr = nml.get_string("blayer", "dzrad_disc_opt");
  if (dzr == "level_ntm1") dzrad_disc_opt = dzrad_ntm1;
  else if (dzr == "smooth_1p5") dzrad_disc_opt = dzrad_1p5dz;
  const std::string dd = nml.get_string("blayer", "dyn_diag");
  if (dd == "zi_l_sea") idyndiag = DynDiag_ZL_corrn;
  else if (dd == "zi_l_cu") idyndiag = DynDiag_ZL_CuOnly;
  else if (dd == "ri_based") idyndiag = DynDiag_Ribased;
  near_neut_z_on_l = nml.get_real("blayer", "near_neut_z_on_l");
  const std::string il = nml.get_string("blayer", "interp_local");
  if (il == "gradients") i_interp_local = i_interp_local_gradients;
  else if (il == "cf_dbdz") i_interp_local = i_interp_local_cf_dbdz;
  const std::string rfm = nml.get_string("blayer", "reduce_fa_mix");
  if (rfm == "inv_and_cu_lcl") Keep_Ri_FA = on;
  else if (rfm == "inv_only") Keep_Ri_FA = except_disc_inv;
  const std::string kc = nml.get_string("blayer", "kprof_cu");
  if (kc == "buoy_integ") kprof_cu = buoy_integ;
  else if (kc == "buoy_integ_low") kprof_cu = buoy_integ_low;
  const std::string bri = nml.get_string("blayer", "bl_res_inv");
  if (bri == "off") bl_res_inv = off;
  else if (bri == "cosine_inv_flux") bl_res_inv = cosine_inv_flux;
  else if (bri == "target_inv_profile") bl_res_inv = target_inv_profile;
  const std::string ngs = nml.get_string("blayer", "ng_stress");
  if (ngs == "BG97_limited") ng_stress = BrownGrant97_limited;
  else if (ngs == "BG97_original") ng_stress = BrownGrant97_original;
  l_new_kcloudtop = nml.get_logical("blayer", "new_kcloudtop");
  l_reset_dec_thres = true;
  const std::string scd = nml.get_string("blayer", "sc_diag_opt");
  if (scd == "orig") sc_diag_opt = sc_diag_orig;
  else if (scd == "cu_relax") sc_diag_opt = sc_diag_cu_relax;
  else if (scd == "cu_rh_max") sc_diag_opt = sc_diag_cu_rh_max;
  else if (scd == "all_rh_max") sc_diag_opt = sc_diag_all_rh_max;
  tke_diag_fac = 1.0;
  // zhloc_depth_fac_in is not set in the case's namelist: rmdi
  zhloc_depth_fac = nml.raw("blayer", "zhloc_depth_fac") ? nml.get_real("blayer", "zhloc_depth_fac") : rmdi;
  improved_tke_diag = nml.get_logical("blayer", "improved_tke_diag");
  l_use_sml_dsc_fixes = nml.get_logical("blayer", "l_use_sml_dsc_fixes");
  l_converge_ga = nml.get_logical("blayer", "l_converge_ga");
  num_sweeps_bflux = nml.get_int("blayer", "num_sweeps_bflux");
  // um_physics_init: the Smagorinsky blending of the Kprof scheme (other options throw in turb_diff_mod::init)
  blending_option = off;
  if (nml.get_logical("mixing", "smagorinsky", false)) {
    const std::string blk = nml.get_string("blayer", "blending_kprof", "");
    if (blk == "blend_smag_fa") blending_option = blend_allpoints;
    else if (blk == "blend_1dbl_fa") blending_option = blend_gridindep_fa;
    else if (blk == "blend_cth_shcu_only") {
      blending_option = blend_cth_shcu_only;
      shallow_cu_maxtop = nml.get_real("blayer", "shallow_cu_maxtop");
    }
    if (blk != "3d_smag") cap_blended_ml = nml.get_logical("blayer", "cap_blended_ml", false);
  }
  ishear_bl = on;
  non_local_bl = on;
  // cv_scheme lambert_lewis (llcs) in um_physics_init switches the non-local scheme and NG stress off
  if (nml.get_string("section_choice", "convection", "none") == "um" &&
      nml.get_string("convection", "cv_scheme") == "lambert_lewis") {
    non_local_bl = off;
    ng_stress = off;
  }
}

// (lower-case names, as the translated code spells them)
constexpr int prandtl = Prandtl, lockmailhot2004 = LockMailhot2004, variable_ric = Variable_RiC;
constexpr double ricrit_sharp = RiCrit_sharp, weightlouistolong = WeightLouisToLong;

}  // namespace lfric::physics::bl_option_mod
