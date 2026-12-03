// Mirror of gas_calc_all_mod (LFRic algorithm): co2_mix_ratio_now, for co2_rad_opt = constant.
#pragma once

#include <stdexcept>
#include <string>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::gas_calc_all_mod {

inline double co2_mix_ratio_now = 0.0;

inline void init(const lfric::NamelistFile& nml) {
  const std::string opt = nml.get_string("radiative_gases", "co2_rad_opt");
  if (opt == "off") co2_mix_ratio_now = 0.0;
  else if (opt == "constant") co2_mix_ratio_now = nml.get_real("radiative_gases", "co2_mix_ratio");
  else throw std::runtime_error("gas_calc_all_mod: co2_rad_opt " + opt + " not ported");
}

}  // namespace lfric::physics::gas_calc_all_mod
