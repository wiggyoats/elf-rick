// Mirror of cloud_inputs_mod (UM): i_bm_ez_opt and its options.
#pragma once

#include <stdexcept>
#include <string>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::cloud_inputs_mod {

constexpr int i_bm_ez_orig = 1;
constexpr int i_bm_ez_subcrit = 2;
constexpr int i_bm_ez_entpar = 3;
inline int i_bm_ez_opt = -2147483647;  // imdi

// The select case on bm_ez_opt in um_physics_init_mod.
inline void init_bm_ez_opt(const lfric::NamelistFile& nml) {
  const std::string o = nml.get_string("cloud", "bm_ez_opt");
  if (o == "orig") i_bm_ez_opt = i_bm_ez_orig;
  else if (o == "subcrit") i_bm_ez_opt = i_bm_ez_subcrit;
  else if (o == "entpar") i_bm_ez_opt = i_bm_ez_entpar;
  else throw std::runtime_error("cloud_inputs_mod: unknown bm_ez_opt " + o);
}

// PC2 homogeneous forcing (pc2_homog_plus_turb)
inline bool l_fixbug_pc2_qcl_incr = true;  // parameter in the Fortran
inline bool l_fixbug_pc2_mixph = true;     // parameter in the Fortran
inline int i_pc2_homog_g_method = -2147483647;  // imdi

// The select case on pc2_homog_g_method in um_physics_init_mod.
inline void init_pc2_homog_g_method(const lfric::NamelistFile& nml) {
  const std::string o = nml.get_string("cloud", "pc2_homog_g_method");
  if (o == "cf") i_pc2_homog_g_method = 1;
  else if (o == "width") i_pc2_homog_g_method = 2;
  else if (o == "rev") i_pc2_homog_g_method = 4;
  else throw std::runtime_error("cloud_inputs_mod: unknown pc2_homog_g_method " + o);
}

// PC2 convection coupling (pc2_conv_coupling kernel, pc2_hom_conv)
inline int i_pc2_erosion_method = -2147483647;    // imdi
inline int i_pc2_erosion_numerics = -2147483647;  // imdi
inline double dbsdtbs_turb_0 = -32768.0 * 32768.0;  // rmdi
inline bool l_pc2_homog_conv_pressure = false;

// The scheme_pc2 case of um_physics_init_mod (idempotent).
inline void init_pc2_conv(const lfric::NamelistFile& nml) {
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
inline int i_pc2_init_method = -2147483647;  // imdi
inline int i_pc2_init_logic = -2147483647;   // imdi
inline double cloud_pc2_tol = -32768.0 * 32768.0;    // rmdi
inline double cloud_pc2_tol_2 = -32768.0 * 32768.0;  // rmdi
inline double ez_max_bm = -32768.0 * 32768.0;        // rmdi
inline double max_sigmas = -32768.0 * 32768.0;       // rmdi
inline double min_sigx_ft = -32768.0 * 32768.0;      // rmdi
inline double turb_var_fac_bm = -32768.0 * 32768.0;  // rmdi
inline double min_sigx_fac = 2.5;
inline bool l_bm_sigma_s_grad = false;
inline bool l_bm_tweaks = false;

// The cloud_pc2_tol assignments, the bimodal options and the scheme_pc2 case of
// um_physics_init_mod for these items (idempotent).
inline void init_pc2_initiation(const lfric::NamelistFile& nml) {
  cloud_pc2_tol = nml.get_real("cloud", "cloud_pc2_tol");
  cloud_pc2_tol_2 = nml.get_real("cloud", "cloud_pc2_tol_2");
  ez_max_bm = nml.get_real("cloud", "ez_max");
  max_sigmas = nml.get_real("cloud", "max_sigmas");
  min_sigx_ft = nml.get_real("cloud", "min_sigx_ft");
  turb_var_fac_bm = nml.get_real("cloud", "turb_var_fac_bm");
  l_bm_sigma_s_grad = nml.get_logical("cloud", "l_bm_sigma_s_grad");
  l_bm_tweaks = nml.get_logical("cloud", "l_bm_tweaks");
  init_bm_ez_opt(nml);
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

}  // namespace lfric::physics::cloud_inputs_mod
