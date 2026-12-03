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

constexpr int imdi = -32768;
constexpr double rmdi = -32768.0 * 32768.0;
// Module defaults of jules_surface_mod: cor_mo_iter, iscrntdiag = imdi, beta_cnv_bl = rmdi (set by init_explicit)
inline int cor_mo_iter = imdi, i_modiscopt = 0, iscrntdiag = imdi, srf_ex_cnv_gust = 0;
inline double beta_cnv_bl = rmdi;
inline bool l_epot_corr = false, l_mo_buoyancy_calc = false;

// jules_physics_init_mod, the jules_surface part (idempotent). Options not ported throw.
inline void init_explicit(const lfric::NamelistFile& nml) {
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

}  // namespace lfric::physics::jules_surface_mod
