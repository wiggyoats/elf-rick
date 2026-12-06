// Mirror of jules_snow_mod (JULES): nsmax (set to 3 in jules_physics_init_mod).
#pragma once

#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::jules_snow_mod {

inline int nsmax = 3;
inline double rho_snow_const = 250.0, maskd = 50.0, snow_hcon = 0.1495;
inline bool l_snowdep_surf = true, l_snow_nocan_hc = true;  // jules_physics_init_mod:380
// snowtherm / sparm
constexpr int ip_snow_cond_yen81 = 0, ip_snow_cond_calonne11 = 1;
inline int i_snow_cond_parm = ip_snow_cond_calonne11;  // jules_physics_init_mod: i_snow_cond_parm = 1
inline double snowloadlai = 4.4;
inline int frac_snow_subl_melt = 1;

// cansnowtile(1:npft) = cansnowpft(1:npft) and unload_rate_u(1:npft), from the jules_snow namelist
// (jules_physics_init_mod; check_jules_snow). Tiles beyond npft are .false. / 0.
inline std::vector<bool> cansnowtile;
inline std::vector<double> unload_rate_u;

inline void init_canopy_snow(const lfric::NamelistFile& nml) {
  cansnowtile.clear();
  const auto raw = nml.raw("jules_snow", "cansnowpft");
  if (raw) {
    std::stringstream ss(*raw);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
      if (tok.find_first_not_of(" \t\r\n") == std::string::npos) continue;
      cansnowtile.push_back(tok.find('t') != std::string::npos || tok.find('T') != std::string::npos);
    }
  }
  unload_rate_u = nml.get_real_list("jules_snow", "unload_rate_u");
}

// ---- added for ice_htc (HYD_B) ----
inline double snow_hcap = 0.63e6;  // module default (LFRic does not set it)

// ---- added for the snow scheme (snow_jls: snowpack, canopysnow, compactsnow, layersnow, relayersnow, snowgrain) ----
// rho_snow_fresh, can_clump, n_lai_exposed, l_embedded_snow, l_snow_albedo live in jules_albedo_mod.hpp (init_albedo).
constexpr int ip_grain_growth_marshall89 = 0, ip_grain_growth_taillandier_et = 1;
constexpr int ip_relayer_linear = 0, ip_relayer_rgrain_inv = 1;
constexpr int ip_basal_melting_off = 0, ip_basal_melting_diag_0 = 1;
constexpr int graupel_as_snow = 0, ignore_graupel = 1;
inline bool l_rho_snow_corr = true, l_et_metamorph = false, l_snow_infilt = false;  // module defaults
inline int i_grain_growth_opt = 0, i_relayer_opt = 0, i_basal_melting_opt = 0, graupel_options = 0;
inline double a_snow_et = 0.0, b_snow_et = 0.0, c_snow_et = 0.0, rho_snow_et_crit = 0.0;
inline double r0 = 50.0, rmax = 2000.0;
inline double snow_ggr[3] = {0.6, 0.06, 0.23e6};  // snow_ggr(1:3)
inline double snowliqcap = 0.05, snowinterceptfact = 0.7, snowunloadfact = 0.4;
inline double rho_firn_pore_restrict = 450.0, rho_firn_pore_closure = 850.0;
inline double dzsnow[3] = {-32768.0 * 32768.0, -32768.0 * 32768.0, -32768.0 * 32768.0};  // rmdi until set (1:nsmax)

// jules_physics_init_mod, the jules_snow part (idempotent).
inline void init_snow(const lfric::NamelistFile& nml) {
  nsmax = 3;
  a_snow_et = 2.8e-6;
  b_snow_et = 0.042;
  c_snow_et = 0.046;
  dzsnow[0] = 0.04;
  dzsnow[1] = 0.12;
  dzsnow[2] = 0.34;
  frac_snow_subl_melt = 1;
  graupel_options = 2;
  const std::string bm = nml.get_string("jules_snow", "i_basal_melting_opt");
  if (bm == "none") i_basal_melting_opt = 0;
  else if (bm == "instant") i_basal_melting_opt = 1;
  else throw std::runtime_error("jules_snow_mod: i_basal_melting_opt " + bm + " not ported");
  const std::string gg = nml.get_string("jules_snow", "i_grain_growth_opt");
  if (gg == "marshall") i_grain_growth_opt = 0;
  else if (gg == "taillandier") i_grain_growth_opt = 1;
  else throw std::runtime_error("jules_snow_mod: i_grain_growth_opt " + gg + " not ported");
  const std::string rl = nml.get_string("jules_snow", "i_relayer_opt");
  if (rl == "original") i_relayer_opt = 0;
  else if (rl == "inverse") i_relayer_opt = 1;
  else throw std::runtime_error("jules_snow_mod: i_relayer_opt " + rl + " not ported");
  i_snow_cond_parm = 1;
  l_et_metamorph = true;
  l_snow_infilt = true;
  l_snow_nocan_hc = true;
  l_snowdep_surf = true;
  rho_snow_et_crit = 150.0;
  snow_hcon = 0.1495;
}

}  // namespace lfric::physics::jules_snow_mod
