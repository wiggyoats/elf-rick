// Mirror of cloud_config_mod (LFRic namelist module): the fsd_* items and rh_crit.
#pragma once

#include <vector>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::cloud_config_mod {

inline bool use_fsd_eff_res = false;
inline double fsd_min_conv_frac = 0.0;
inline double fsd_conv_const = 0.0;
inline double fsd_nonconv_liq_const = 0.0;
inline double fsd_nonconv_ice_const = 0.0;

inline std::vector<double> rh_crit;

inline void init_rh_crit(const lfric::NamelistFile& nml) { rh_crit = nml.get_real_list("cloud", "rh_crit"); }

inline void init_fsd(const lfric::NamelistFile& nml) {
  use_fsd_eff_res = nml.get_logical("cloud", "use_fsd_eff_res");
  fsd_min_conv_frac = nml.get_real("cloud", "fsd_min_conv_frac");
  fsd_conv_const = nml.get_real("cloud", "fsd_conv_const");
  fsd_nonconv_liq_const = nml.get_real("cloud", "fsd_nonconv_liq_const");
  fsd_nonconv_ice_const = nml.get_real("cloud", "fsd_nonconv_ice_const");
}

}  // namespace lfric::physics::cloud_config_mod
