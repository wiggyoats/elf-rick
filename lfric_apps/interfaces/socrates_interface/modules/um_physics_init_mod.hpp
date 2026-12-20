// The aerosol-mode sizes of um_physics_init_mod used by the SOCRATES kernels (no RADAER, no easy aerosol):
// n_aer_mode_* = n_radaer_mode (+1 for easyaerosol), mode_dimen, sw_band_mode, lw_band_mode.
#pragma once

#include <stdexcept>

#include "infrastructure/namelist.hpp"
#include "interfaces/socrates_interface/modules/aerosol_config_mod_soc.hpp"

namespace lfric::physics::um_physics_init_mod {

inline int n_radaer_mode = 0;
inline int n_aer_mode_sw = 0, n_aer_mode_lw = 0, mode_dimen = 1, sw_band_mode = 1, lw_band_mode = 1;

// n_sw_band, n_lw_band: from socrates_init (the spectral files)
inline void init(const lfric::NamelistFile& nml, int n_sw_band, int n_lw_band) {
  aerosol_config_mod_soc::init(nml);
  // RADAER's six modes (n_radaer_mode = 6) with aerosol = um and l_radaer; none otherwise
  n_radaer_mode = (aerosol_config_mod_soc::l_radaer && nml.get_string("section_choice", "aerosol", "none") == "um") ? 6 : 0;
  n_aer_mode_sw = aerosol_config_mod_soc::easyaerosol_sw ? n_radaer_mode + 1 : n_radaer_mode;
  n_aer_mode_lw = aerosol_config_mod_soc::easyaerosol_lw ? n_radaer_mode + 1 : n_radaer_mode;
  mode_dimen = std::max({n_aer_mode_sw, n_aer_mode_lw, 1});
  sw_band_mode = std::max(n_aer_mode_sw * n_sw_band, 1);
  lw_band_mode = std::max(n_aer_mode_lw * n_lw_band, 1);
}

}  // namespace lfric::physics::um_physics_init_mod
