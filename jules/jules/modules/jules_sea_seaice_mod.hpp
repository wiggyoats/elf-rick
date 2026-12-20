// Mirror of jules_sea_seaice_mod (JULES): nice, emis_sea, emis_sice.
#pragma once

#include <cctype>
#include <stdexcept>
#include <string>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::jules_sea_seaice_mod {

inline int nice = 0;
inline double emis_sea = 1.0, emis_sice = 1.0;

// jules_control_init (nice) and jules_physics_init (emis_sea, emis_sice).
inline void init(const lfric::NamelistFile& nml) {
  nice = nml.get_int("jules_sea_seaice", "nice");
  emis_sea = nml.get_real("jules_sea_seaice", "emis_sea");
  emis_sice = nml.get_real("jules_sea_seaice", "emis_sice");
}

// ---- the rest of the module used by the explicit surface scheme (jules_exp) ----
constexpr double rmdi = -32768.0 * 32768.0;
constexpr int ip_ss_solid = -1, ip_ss_fixed = 0, ip_ss_surf_div = 1, ip_ss_surf_div_int = 2, ip_ss_coare_mq = 3,
              ip_ss_surf_div_coupled = 4, ip_ss_surf_div_int_coupled = 5;
constexpr int ip_hwdrag_null = 0, ip_hwdrag_limited = 1, ip_hwdrag_reduced_v1 = 2;
constexpr double z_10m = 10.0;

inline int nice_use = 0, iseasurfalg = ip_ss_fixed, i_high_wind_drag = ip_hwdrag_null;
inline bool l_ctile = false, l_iceformdrag_lupkes = false, l_stability_lupkes = false, l_10m_neut = true,
            l_use_dtstar_sea = false, l_icerough_prognostic = false, l_sice_swpen = false;
inline bool l_sice_heatflux = false, l_saldep_freeze = false, l_tstar_sice_new = true, l_sice_multilayers = false;
inline double kappai = 2.09, kappai_snow = 0.31, dtice = 0.0;
inline bool specified_roughness = false;  // iseasurfalg == iseasurfalg_specified_roughness (the configuration key)
inline double z0m_specified = rmdi, z0h_specified = rmdi;
inline bool buddy_sea_on = false;  // buddy_sea == on
inline double z0miz = 1.0e-1, z0sice = 3.0e-3, z0h_z0m_miz = 1.0, z0h_z0m_sice = 1.0, z0hsea = 4.0e-5,
              SeaSalinityFactor = 1.0, charnock = 0.011, cdn_max_sea = rmdi, cdn_hw_sea = rmdi, u_cdn_max = rmdi,
              u_cdn_hw = rmdi, hcap_sea = 0.0, beta_evap = rmdi, a_chrn_coare = 0.0017, b_chrn_coare = -0.005,
              u10_min_coare = 0.0, u10_max_coare = 19.0;
inline double h_freeboard_min = 0.286, h_freeboard_max = 0.534, beta_floe = 1.0, d_floe_min = 8.0,
              d_floe_max = 300.0, ss_floe = 0.5, ce_floe = 0.222;

// jules_physics_init_mod, the jules_sea_seaice part (idempotent). Options not ported throw.
inline void init_explicit(const lfric::NamelistFile& nml) {
  init(nml);
  nice_use = nice;  // jules_control_init
  const std::string alg = nml.get_string("jules_sea_seaice", "iseasurfalg");
  if (alg == "surf_div") iseasurfalg = ip_ss_surf_div;
  else if (alg == "coare") iseasurfalg = ip_ss_coare_mq;
  else if (alg == "specified_roughness") {
    // jules_physics_init_mod has no case for it: iseasurfalg keeps its default, ip_ss_fixed (the kernel sets l_spec_z0)
    iseasurfalg = ip_ss_fixed;
    specified_roughness = true;
    z0m_specified = nml.get_real("jules_sea_seaice", "z0m_specified");
    z0h_specified = nml.get_real("jules_sea_seaice", "z0h_specified");
  } else throw std::runtime_error("jules_sea_seaice_mod: iseasurfalg " + alg + " not ported");
  const std::string hw = nml.get_string("jules_sea_seaice", "i_high_wind_drag");
  if (hw == "null") i_high_wind_drag = ip_hwdrag_null;
  else if (hw == "limited") i_high_wind_drag = ip_hwdrag_limited;
  else if (hw == "reduced_v1") i_high_wind_drag = ip_hwdrag_reduced_v1;
  else throw std::runtime_error("jules_sea_seaice_mod: i_high_wind_drag " + hw + " not ported");
  std::string bs = nml.get_string("jules_sea_seaice", "buddy_sea");
  for (auto& ch : bs) ch = char(std::tolower(static_cast<unsigned char>(ch)));
  buddy_sea_on = (bs == "on");
  a_chrn_coare = 0.0016;
  b_chrn_coare = -0.0035;
  u10_max_coare = 22.0;
  beta_evap = nml.get_real("jules_sea_seaice", "beta_evap");
  cdn_hw_sea = nml.get_real("jules_sea_seaice", "cdn_hw_sea");
  cdn_max_sea = nml.get_real("jules_sea_seaice", "cdn_max_sea");
  l_10m_neut = nml.get_logical("jules_sea_seaice", "l_10m_neut");
  l_ctile = true;
  l_iceformdrag_lupkes = nml.get_logical("jules_sea_seaice", "l_iceformdrag_lupkes");
  l_stability_lupkes = nml.get_logical("jules_sea_seaice", "l_stability_lupkes");
  l_use_dtstar_sea = nml.get_logical("jules_sea_seaice", "l_use_dtstar_sea");
  if (l_use_dtstar_sea) hcap_sea = nml.get_real("jules_sea_seaice", "hcap_sea");
  l_sice_heatflux = nml.get_logical("jules_sea_seaice", "l_sice_heatflux");
  kappai = nml.get_real("jules_sea_seaice", "kappai");
  kappai_snow = nml.get_real("jules_sea_seaice", "kappai_snow");
  dtice = nml.get_real("jules_sea_seaice", "dtice");
  l_saldep_freeze = false;
  l_tstar_sice_new = true;      // .not. l_couple_sea_ice
  l_sice_multilayers = false;   // .not. l_couple_sea_ice
  SeaSalinityFactor = 0.98;
  u_cdn_hw = nml.get_real("jules_sea_seaice", "u_cdn_hw");
  u_cdn_max = nml.get_real("jules_sea_seaice", "u_cdn_max");
  z0h_z0m_miz = 0.2;
  z0h_z0m_sice = 0.2;
  z0sice = 5.0e-4;
  // l_couple_sea_ice (derived_config) is false in this configuration: no sea-ice shortwave penetration.
  l_sice_swpen = false;
}

}  // namespace lfric::physics::jules_sea_seaice_mod
