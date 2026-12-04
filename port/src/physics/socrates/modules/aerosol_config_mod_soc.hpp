// The items of aerosol_config_mod (LFRic &aerosol namelist) that the SOCRATES radiation kernels read
// (all default to .false.). Separate from um/modules/aerosol_config_mod.hpp, which other kernels own.
#pragma once

#include "infrastructure/namelist.hpp"
#include "physics/um/f2c_rt.hpp"

namespace lfric::physics::aerosol_config_mod_soc {

inline lg l_radaer = false;
inline lg easyaerosol_sw = false, easyaerosol_lw = false;
inline lg sulphuric_strat_climatology = false;

inline void init(const lfric::NamelistFile& nml) {
  auto get = [&](const char* k) { return nml.has_group("aerosol") && nml.raw("aerosol", k) ? nml.get_logical("aerosol", k) : false; };
  l_radaer = get("l_radaer");
  easyaerosol_sw = get("easyaerosol_sw");
  easyaerosol_lw = get("easyaerosol_lw");
  sulphuric_strat_climatology = get("sulphuric_strat_climatology");
}

}  // namespace lfric::physics::aerosol_config_mod_soc
