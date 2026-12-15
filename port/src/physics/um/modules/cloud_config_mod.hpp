// Mirror of cloud_config_mod (LFRic namelist module): the fsd_* items and rh_crit.
#pragma once

#include <string>
#include <vector>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::cloud_config_mod {

inline bool use_fsd_eff_res = false;
inline double fsd_min_conv_frac = 0.0;
inline double fsd_conv_const = 0.0;
inline double fsd_nonconv_liq_const = 0.0;
inline double fsd_nonconv_ice_const = 0.0;

inline std::vector<double> rh_crit;

inline constexpr int scheme_bimodal = 2037504971;
inline constexpr int scheme_pc2 = 781149684;
inline constexpr int scheme_smith = 1132270644;
inline int scheme = -2147483647;  // emdi
inline void init_scheme(const lfric::NamelistFile& nml) {
  const std::string k = nml.get_string("cloud", "scheme", "");
  if (k == "pc2") scheme = scheme_pc2;
  else if (k == "bimodal") scheme = scheme_bimodal;
  else if (k == "smith") scheme = scheme_smith;
}

// (the Fortran array has number_of_layers values: those the namelist does not give are rmdi)
inline void init_rh_crit(const lfric::NamelistFile& nml) {
  rh_crit = nml.get_real_list("cloud", "rh_crit");
  const int n = nml.get_int("extrusion", "number_of_layers");
  if (int(rh_crit.size()) < n) rh_crit.resize(n, -1073741824.0);
}

inline void init_fsd(const lfric::NamelistFile& nml) {
  use_fsd_eff_res = nml.get_logical("cloud", "use_fsd_eff_res");
  fsd_min_conv_frac = nml.get_real("cloud", "fsd_min_conv_frac");
  fsd_conv_const = nml.get_real("cloud", "fsd_conv_const");
  fsd_nonconv_liq_const = nml.get_real("cloud", "fsd_nonconv_liq_const");
  fsd_nonconv_ice_const = nml.get_real("cloud", "fsd_nonconv_ice_const");
}

}  // namespace lfric::physics::cloud_config_mod
