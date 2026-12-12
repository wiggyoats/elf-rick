// Mirror of cloud_inputs_mod (UM): i_bm_ez_opt and its options.
#pragma once

#include <stdexcept>
#include <string>
#include <vector>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::cloud_inputs_mod {

// section_choice cloud = 'um'.  With cloud = 'none' (the &cloud group absent) the cloud_config_mod items keep their
// defaults (emdi, rmdi) and um_physics_init sets only i_cld_vn = i_cld_off, forced_cu = off and rhcrit(1) = 0.96;
// every other cloud_inputs_mod item keeps its module default.
inline bool cloud_um(const lfric::NamelistFile& nml) {
  const std::string c = nml.get_string("section_choice", "cloud", "none");  // absent: emdi, not um
  if (c != "um" && c != "none") throw std::runtime_error("cloud_inputs_mod: cloud = " + c + " not ported");
  return c == "um";
}

constexpr int i_bm_ez_orig = 1;
constexpr int i_bm_ez_subcrit = 2;
constexpr int i_bm_ez_entpar = 3;
inline int i_bm_ez_opt = -32768;  // imdi

// The select case on bm_ez_opt in um_physics_init_mod.
inline void init_bm_ez_opt(const lfric::NamelistFile& nml) {
  if (!cloud_um(nml)) return;
  if (!nml.raw("cloud", "bm_ez_opt")) return;  // (omitted: emdi, matching no case)
  const std::string o = nml.get_string("cloud", "bm_ez_opt");
  if (o == "orig") i_bm_ez_opt = i_bm_ez_orig;
  else if (o == "subcrit") i_bm_ez_opt = i_bm_ez_subcrit;
  else if (o == "entpar") i_bm_ez_opt = i_bm_ez_entpar;
  else throw std::runtime_error("cloud_inputs_mod: unknown bm_ez_opt " + o);
}

// PC2 homogeneous forcing (pc2_homog_plus_turb)
inline bool l_fixbug_pc2_qcl_incr = true;  // parameter in the Fortran
inline bool l_fixbug_pc2_mixph = true;     // parameter in the Fortran
inline int i_pc2_homog_g_method = -32768;  // imdi

// The select case on pc2_homog_g_method in um_physics_init_mod.
inline void init_pc2_homog_g_method(const lfric::NamelistFile& nml) {
  if (!cloud_um(nml)) return;
  if (nml.get_string("cloud", "scheme") != "pc2") return;  // set in the scheme_pc2 case only
  const std::string o = nml.get_string("cloud", "pc2_homog_g_method");
  if (o == "cf") i_pc2_homog_g_method = 1;
  else if (o == "width") i_pc2_homog_g_method = 2;
  else if (o == "rev") i_pc2_homog_g_method = 4;
  else throw std::runtime_error("cloud_inputs_mod: unknown pc2_homog_g_method " + o);
}

// PC2 convection coupling (pc2_conv_coupling kernel, pc2_hom_conv)
inline int i_pc2_erosion_method = -32768;    // imdi
inline int i_pc2_erosion_numerics = -32768;  // imdi
inline double dbsdtbs_turb_0 = -32768.0 * 32768.0;  // rmdi
inline bool l_pc2_homog_conv_pressure = false;

// The scheme_pc2 case of um_physics_init_mod (idempotent).
inline void init_pc2_conv(const lfric::NamelistFile& nml) {
  if (!cloud_um(nml)) return;
  dbsdtbs_turb_0 = nml.get_real("cloud", "dbsdtbs_turb_0");
  // cv_scheme == comorph: forced_cu_cca and the pressure forcing
  l_pc2_homog_conv_pressure = nml.get_string("convection", "cv_scheme") == "comorph";
  i_pc2_erosion_method = 3;  // pc2eros_hybrid_sidesonly
  const std::string n = nml.get_string("cloud", "pc2_erosion_numerics");
  if (n == "explicit") i_pc2_erosion_numerics = 1;
  else if (n == "implicit") i_pc2_erosion_numerics = 2;
  else if (n == "analytic") i_pc2_erosion_numerics = 3;
  else throw std::runtime_error("cloud_inputs_mod: unknown pc2_erosion_numerics " + n);
}

// PC2 initiation (pc2_initiation_ctl, pc2_bm_initiate, bm_ez_diagnosis)
inline int i_pc2_init_method = -32768;  // imdi
inline int i_pc2_init_logic = -32768;   // imdi
inline double cloud_pc2_tol = -32768.0 * 32768.0;    // rmdi
inline double cloud_pc2_tol_2 = -32768.0 * 32768.0;  // rmdi
inline double ez_max_bm = -32768.0 * 32768.0;        // rmdi
inline double max_sigmas = -32768.0 * 32768.0;       // rmdi
inline double min_sigx_ft = -32768.0 * 32768.0;      // rmdi
inline double turb_var_fac_bm = -32768.0 * 32768.0;  // rmdi
inline double min_sigx_fac = 2.5;
inline bool l_bm_sigma_s_grad = false;
inline bool l_bm_tweaks = false;
// (added for bm_ctl) ice cloud fraction method; um_physics_init_mod always sets min_liq_overlap
constexpr int smith_orig = 1, cloud_top_temp = 2, min_liq_overlap = 3, min_liq_overlap_local = 4;
inline int ice_fraction_method = min_liq_overlap;
inline double ent_coef_bm = -32768.0 * 32768.0;  // rmdi (bm_ez_opt entpar only)

// The cloud_pc2_tol assignments, the bimodal options and the scheme_pc2 case of
// um_physics_init_mod for these items (idempotent).
inline void init_pc2_initiation(const lfric::NamelistFile& nml) {
  if (!cloud_um(nml)) return;
  cloud_pc2_tol = nml.get_real("cloud", "cloud_pc2_tol");
  cloud_pc2_tol_2 = nml.get_real("cloud", "cloud_pc2_tol_2");
  // (the bimodal items are only in the namelist for the bimodal scheme (rose-meta triggers); an omitted one is the
  // configuration's missing value: rmdi, or .false.)
  const auto real_or_rmdi = [&](const char* k) { return nml.raw("cloud", k) ? nml.get_real("cloud", k) : -32768.0 * 32768.0; };
  ez_max_bm = real_or_rmdi("ez_max");
  max_sigmas = real_or_rmdi("max_sigmas");
  min_sigx_ft = real_or_rmdi("min_sigx_ft");
  turb_var_fac_bm = real_or_rmdi("turb_var_fac_bm");
  l_bm_sigma_s_grad = nml.get_logical("cloud", "l_bm_sigma_s_grad", false);
  l_bm_tweaks = nml.get_logical("cloud", "l_bm_tweaks", false);
  // ent_coef_bm_in is rmdi when the &cloud namelist omits it
  ent_coef_bm = nml.raw("cloud", "ent_coef_bm") ? nml.get_real("cloud", "ent_coef_bm") : -32768.0 * 32768.0;
  init_bm_ez_opt(nml);
  if (nml.get_string("cloud", "scheme") != "pc2") return;  // pc2_init_logic/method are set in the scheme_pc2 case only
  const std::string l = nml.get_string("cloud", "pc2_init_logic");
  if (l == "original") i_pc2_init_logic = 1;
  else if (l == "smooth") i_pc2_init_logic = 3;
  else if (l == "smooth_fix") i_pc2_init_logic = 4;
  else throw std::runtime_error("cloud_inputs_mod: unknown pc2_init_logic " + l);
  const std::string m = nml.get_string("cloud", "pc2_init_method");
  if (m == "smith") i_pc2_init_method = 1;
  else if (m == "bimodal") i_pc2_init_method = 2;
  else throw std::runtime_error("cloud_inputs_mod: unknown pc2_init_method " + m);
}


// Cloud items used by the large-scale precipitation (um_physics_init_mod, UM cloud scheme settings).
constexpr int i_cld_off = 0, i_cld_smith = 1, i_cld_pc2 = 2, i_cld_bimodal = 3;
constexpr int ignore_shear = 0, original_but_wrong = 1, real_shear = 2;
inline int i_cld_vn = -32768;  // imdi
inline int falliceshear_method = -32768;
inline bool l_subgrid_qv = false;
inline double ice_width = -1073741824.0, cff_spread_rate = -1073741824.0;
inline double rhcrit[86];  // rhcrit(1:model_levels), Fortran index k is rhcrit[k]

inline void init_precip_cloud(const lfric::NamelistFile& nml) {
  rhcrit[1] = 0.96;
  if (!cloud_um(nml)) {
    i_cld_vn = i_cld_off;
    return;
  }
  cff_spread_rate = nml.get_real("cloud", "cff_spread_rate");
  const std::string f = nml.get_string("cloud", "falliceshear_method");
  if (f == "off") falliceshear_method = ignore_shear;
  else if (f == "constant") falliceshear_method = original_but_wrong;
  else if (f == "real") falliceshear_method = real_shear;
  else throw std::runtime_error("cloud_inputs_mod: unknown falliceshear_method " + f);
  // ice_width is only in the namelist when subgrid_qv is on (rose-meta trigger); otherwise the cloud_config_mod default rmdi
  ice_width = nml.raw("cloud", "ice_width") ? nml.get_real("cloud", "ice_width") : -1073741824.0;
  l_subgrid_qv = nml.get_logical("cloud", "subgrid_qv");
  const std::vector<double> rh = nml.get_real_list("cloud", "rh_crit");
  for (std::size_t k = 0; k < rh.size() && k < 85; ++k) rhcrit[k + 1] = rh[k];
  const std::string sch = nml.get_string("cloud", "scheme");
  if (sch == "pc2") i_cld_vn = i_cld_pc2;
  else if (sch == "smith") i_cld_vn = i_cld_smith;
  else if (sch == "bimodal") i_cld_vn = i_cld_bimodal;
  else throw std::runtime_error("cloud_inputs_mod: cloud scheme " + sch + " not ported for the precipitation");
}


// Items of the cloud scheme settings used by the boundary layer (um_physics_init_mod).
constexpr int forced_cu_off = 0, forced_cu_on = 1, cbl_and_cu = 2, forced_cu_cca = 3;
constexpr int rhcpt_off = 0, rhcpt_tke_based = 2;
inline int forced_cu = -32768;  // imdi
inline int i_rhcpt = -32768;    // imdi
constexpr int imdi_rhcpt = -32768;

// rh_crit_opt and the scheme_pc2 forced_cu setting (cloud = 'um', scheme = 'pc2'; idempotent).
inline void init_bl_cloud(const lfric::NamelistFile& nml) {
  if (!cloud_um(nml)) {
    forced_cu = forced_cu_off;
    return;
  }
  const std::string o = nml.get_string("cloud", "rh_crit_opt");
  if (o == "namelist") i_rhcpt = rhcpt_off;
  else if (o == "tke") i_rhcpt = rhcpt_tke_based;
  else throw std::runtime_error("cloud_inputs_mod: unknown rh_crit_opt " + o);
  const std::string sch = nml.get_string("cloud", "scheme");
  if (sch == "bimodal" || sch == "smith") {  // scheme_bimodal, scheme_smith: forced_cu = off
    forced_cu = forced_cu_off;
    return;
  }
  if (sch != "pc2") throw std::runtime_error("cloud_inputs_mod: cloud scheme " + sch + " not ported for forced_cu");
  forced_cu = nml.get_string("convection", "cv_scheme") == "comorph" ? forced_cu_cca : cbl_and_cu;
}

// um_physics_init_mod: forced_cu_fac = 0.5
inline double forced_cu_fac = 0.5;


// (added for conv_gr)
// um_physics_init_mod (cloud = 'um', scheme = 'pc2'): i_pc2_conv_coupling = 3, allicetdegc = -20, starticetkelvin = 263.15
inline int i_pc2_conv_coupling = 3;
inline double starticetkelvin = 263.15;
inline double allicetdegc = -20.0;


// (added for CoMorph) set by cm_config init from &cloud
inline bool l_cloud_call_b4_conv = false;
inline bool l_ensure_max_in_cloud_pc2 = false;

// (added for the Smith scheme, ls_arcld/ls_cld) cloud_inputs_mod's area-cloud and empirically adjusted cloud
// fraction items: um_physics_init sets i_eacf = not_mixph always, and i_cld_area = acf_cusack for Smith, acf_off
// for PC2 and bimodal (set by init_cloud_area).
constexpr int all_clouds = 1, not_mixph = 2;
inline int i_eacf = not_mixph;
inline int i_cld_area = -32768;  // imdi
inline int cloud_fraction_method = 1;
inline double overlap_ice_liquid = -1.0, ctt_weight = 0.333, t_weight = 0.333, qsat_fixed = 0.1e-3, sub_cld = 0.225;
inline void init_cloud_area(const lfric::NamelistFile& nml) {
  if (!cloud_um(nml)) return;
  i_cld_area = nml.get_string("cloud", "scheme") == "smith" ? 1 : 0;  // acf_cusack : acf_off
}

}  // namespace lfric::physics::cloud_inputs_mod
