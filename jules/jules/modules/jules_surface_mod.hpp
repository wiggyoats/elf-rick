// Mirror of jules_surface_mod (JULES): formdrag and its options.
#pragma once

#include <stdexcept>
#include <string>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::jules_surface_mod {

constexpr int no_drag = 0, effective_z0 = 1, explicit_stress = 2;

inline int formdrag = no_drag;

// jules_physics_init: formdrag from the jules_surface namelist (idempotent).
inline void init_formdrag(const lfric::NamelistFile& nml) {
  const std::string f = nml.get_string("jules_surface", "formdrag");
  if (f == "none") formdrag = no_drag;
  else if (f == "eff_z0") formdrag = effective_z0;
  else if (f == "dist_drag") formdrag = explicit_stress;
}

// fm_drag (bl_exp): fd_hill_option (capped_lowhill = 2), fd_stability_dep (0 none, 1 surf_ri), orog_drag_param
constexpr int steep_hill = 0, low_hill = 1, capped_lowhill = 2;
inline int fd_hill_option = -32768, fd_stability_dep = -32768;
inline double orog_drag_param = -32768.0 * 32768.0;
inline void init_fm_drag(const lfric::NamelistFile& nml) {
  init_formdrag(nml);
  if (formdrag != explicit_stress) return;  // the fm_drag options are read only when used
  const std::string h = nml.get_string("jules_surface", "fd_hill_option");
  if (h == "capped_lowhill") fd_hill_option = capped_lowhill;
  else throw std::runtime_error("jules_surface_mod: fd_hill_option " + h + " not ported");
  const std::string sd = nml.get_string("jules_surface", "fd_stability_dep");
  if (sd == "none") fd_stability_dep = 0;
  else if (sd == "surf_ri") fd_stability_dep = 1;
  else throw std::runtime_error("jules_surface_mod: fd_stability_dep " + sd + " not ported");
  orog_drag_param = nml.get_real("jules_surface", "orog_drag_param");
}

// ---- the rest of the module used by the explicit surface scheme (jules_exp) ----
constexpr int off = 0, on = 1;
constexpr int Limit_ObukhovL = 3, Improve_Initial_Guess = 4;
constexpr int IP_SrfExWithCnv = 1;
constexpr int ip_scrndecpl1 = 1, ip_scrndecpl2 = 2, ip_scrndecpl3 = 3;
constexpr double beta = 0.08, third = 1.0 / 3.0, beta_cndd = 0.04, cnst_cndd_0 = 1.0, cnst_cndd_1 = 6.004e02,
                 cnst_cndd_2 = -4.375e03, min_wind = 1.0e-3, min_ustar = min_wind / 50.0, Ri_m = 10.0;
constexpr double a = 1.0, b = 2.0 / 3.0, c = 5.0, d = 0.35, c_over_d = c / d;
constexpr double z_obs_tq = 1.5, z_obs_wind = 10.0;
constexpr bool eff_int = false;
constexpr double h_blend_min = 0.0;
constexpr bool l_aggregate = false;

// ---- added for physiol / sf_stom / leaf / raero / cancap ----
constexpr int iter = 3;
constexpr double ratio = 1.6, ratio_o3 = 1.67, o2 = 0.23, cmass = 0.40, ah = 10.0, cz = 4.0;
inline bool l_flake_model = false;  // module default .false.
inline double beta1 = -1073741824.0, beta2 = -1073741824.0, fwe_c3 = -1073741824.0, fwe_c4 = -1073741824.0,
              hleaf = -1073741824.0, hwood = -1073741824.0;  // rmdi until set
// jules_physics_init_mod, the jules_surface vegetation part (idempotent).
inline void init_veg(const lfric::NamelistFile& nml) {
  auto opt = [&](const char* k, double& v) {
    if (nml.raw("jules_surface", k)) v = nml.get_real("jules_surface", k);
  };
  opt("beta1", beta1);
  opt("beta2", beta2);
  opt("fwe_c3", fwe_c3);
  opt("fwe_c4", fwe_c4);
  opt("hleaf", hleaf);
  opt("hwood", hwood);
  l_flake_model = nml.get_logical("jules_surface", "l_flake_model", false);
}
// tilepts / sparm (jules_physics_init_mod); defaults of the module otherwise
inline int all_tiles = 0;  // 0 'off', 1 'on'
inline bool l_elev_land_ice = false, l_vary_z0m_soil = false;
inline bool l_urban2t = false;
inline int i_aggregate_opt = 0;  // only used with l_aggregate
inline void init_tiles(const lfric::NamelistFile& nml) {
  const std::string at = nml.get_string("jules_surface", "all_tiles");
  if (at == "off") all_tiles = 0;
  else if (at == "on") all_tiles = 1;
  else throw std::runtime_error("jules_surface_mod: all_tiles " + at + " not ported");
  l_elev_land_ice = nml.get_logical("jules_surface", "l_elev_land_ice", false);
  l_vary_z0m_soil = nml.get_logical("jules_surface", "l_vary_z0m_soil", false);
  l_urban2t = nml.get_logical("jules_surface", "l_urban2t", false);
}

constexpr int imdi = -32768;
constexpr double rmdi = -32768.0 * 32768.0;
// Module defaults of jules_surface_mod: cor_mo_iter, iscrntdiag = imdi, beta_cnv_bl = rmdi (set by init_explicit)
inline int cor_mo_iter = imdi, i_modiscopt = 0, iscrntdiag = imdi, srf_ex_cnv_gust = 0;
inline double beta_cnv_bl = rmdi;
inline bool l_epot_corr = false, l_mo_buoyancy_calc = false;

// jules_physics_init_mod, the jules_surface part (idempotent). Options not ported throw.
inline void init_explicit(const lfric::NamelistFile& nml) {
  // (jules_land_sf_explicit's correction of the downward longwave for the tiles' elevation, lw_down_elevcorr_surft)
  if (nml.get_logical("jules_surface", "l_elev_lw_down", false))
    throw std::runtime_error("jules_surface_mod: l_elev_lw_down not ported");
  init_formdrag(nml);
  beta_cnv_bl = nml.get_real("jules_surface", "beta_cnv_bl");
  const std::string cmi = nml.get_string("jules_surface", "cor_mo_iter");
  if (cmi == "lim_oblen") cor_mo_iter = Limit_ObukhovL;
  else if (cmi == "improved") cor_mo_iter = Improve_Initial_Guess;
  else throw std::runtime_error("jules_surface_mod: cor_mo_iter " + cmi + " not ported");
  const std::string mo = nml.get_string("jules_surface", "i_modiscopt");
  if (mo == "on") i_modiscopt = on;
  else throw std::runtime_error("jules_surface_mod: i_modiscopt " + mo + " not ported");
  const std::string sd = nml.get_string("jules_surface", "iscrntdiag");
  if (sd == "decoupled_trans") iscrntdiag = ip_scrndecpl2;
  else throw std::runtime_error("jules_surface_mod: iscrntdiag " + sd + " not ported");
  srf_ex_cnv_gust = nml.get_logical("jules_surface", "srf_ex_cnv_gust") ? IP_SrfExWithCnv : 0;
  l_epot_corr = nml.get_logical("jules_surface", "l_epot_corr");
  l_mo_buoyancy_calc = nml.get_logical("jules_surface", "l_mo_buoyancy_calc");
}

// ---- added for surf_hyd / ice_htc (HYD_B) ----
inline bool l_point_data = false;    // module default; not read from the namelist: the model refuses .true. (gungho_model.cpp)
inline bool l_land_ice_imp = false;  // module default; LFRic sets it from the namelist
inline void init_land_ice(const lfric::NamelistFile& nml) {
  l_land_ice_imp = nml.get_logical("jules_surface", "l_land_ice_imp");
}

constexpr int use_bulk_ri = 2;  // fd_stability_dep option (not offered by LFRic)

}  // namespace lfric::physics::jules_surface_mod
