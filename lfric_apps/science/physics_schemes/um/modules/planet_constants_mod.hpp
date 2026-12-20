// Mirror of planet_constants_mod (UM): the real_um items set by
// set_planet_constants from the LFRic &planet namelist (and the water constants).
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::planet_constants_mod {

// driver_water_constants_mod
constexpr double gas_constant_h2o = 461.51;
constexpr double latent_heat_h2o_condensation = 2.501e6;
constexpr double latent_heat_h2o_fusion = 0.334e6;
constexpr double rv = gas_constant_h2o;  // planet_constants_mod parameter rv

inline double r = 0.0, cp = 0.0, g = 0.0, pref = 0.0, repsilon = 0.0, recip_epsilon = 0.0, kappa = 0.0;
inline double p_zero = 0.0, recip_kappa = 0.0, grcp = 0.0, lcrcp = 0.0, lfrcp = 0.0, ls = 0.0, lsrcp = 0.0;
inline double c_virtual = 0.0, etar = 0.0, one_minus_epsilon = 0.0;
constexpr double vkman = 0.4;
inline double omega = 0.0, two_omega = 0.0;
inline bool initialised = false;

// set_planet_constants (idempotent).
inline void init(const lfric::NamelistFile& nml) {
  if (initialised) return;
  const double rd = nml.get_real("planet", "rd");
  const double lfric_cp = nml.get_real("planet", "cp");
  const double gravity = nml.get_real("planet", "gravity");
  const double lfric_p_zero = nml.get_real("planet", "p_zero");
  const double epsilon = rd / gas_constant_h2o;  // planet_config_mod
  const double lfric_recip_epsilon = gas_constant_h2o / rd;
  r = rd;
  cp = lfric_cp;
  g = gravity;
  pref = lfric_p_zero;
  repsilon = epsilon;
  recip_epsilon = lfric_recip_epsilon;
  kappa = rd / lfric_cp;
  p_zero = pref;
  recip_kappa = 1.0 / kappa;
  c_virtual = 1.0 / epsilon - 1.0;
  etar = 1.0 / (1.0 - epsilon);
  one_minus_epsilon = 1.0 - epsilon;
  grcp = gravity / lfric_cp;
  lcrcp = latent_heat_h2o_condensation / lfric_cp;
  lfrcp = latent_heat_h2o_fusion / lfric_cp;
  ls = latent_heat_h2o_condensation + latent_heat_h2o_fusion;
  lsrcp = (latent_heat_h2o_condensation + latent_heat_h2o_fusion) / lfric_cp;
  omega = nml.get_real("planet", "omega");
  two_omega = 2.0 * omega;
  initialised = true;
}


// (added for conv_gr)
inline double recip_a2 = 0;  // set in init


// (added for conv_gr)
inline double planet_radius = -32768.0 * 32768.0;  // rmdi

// The extrusion namelist's planet_radius and the derived 1/a^2 (set_planet_constants).
inline void init_radius(const lfric::NamelistFile& nml) {
  const double radius = nml.get_real("extrusion", "planet_radius");
  planet_radius = radius;
  recip_a2 = 1.0 / (radius * radius);  // radius**2_i_def is radius*radius
}

// (the r_bl copies: real64 like the originals)
inline double &g_bl = g, &grcp_bl = grcp, &lcrcp_bl = lcrcp, &lsrcp_bl = lsrcp, &c_virtual_bl = c_virtual;
constexpr double vkman_bl = vkman;

}  // namespace lfric::physics::planet_constants_mod
